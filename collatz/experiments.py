"""Small reproducible experiments. Run with python -m collatz.experiments."""
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import platform
import random
import sqlite3
import statistics
import subprocess
import sys
import time

from .native import Native
from .sampling import m1, m2, population, uniform
from .screen import screen
from .trajectory import evaluate, reference


def metadata():
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=Path(__file__).resolve().parent,
                                       text=True, stderr=subprocess.DEVNULL).strip()
    try:
        commit, dirty = git("rev-parse", "HEAD"), bool(git("status", "--porcelain", "--untracked-files=no"))
    except (OSError, subprocess.CalledProcessError):
        commit, dirty = None, None
    return dict(commit=commit, tracked_changes=dirty, python=sys.version.split()[0],
                platform=platform.platform(), cpu=platform.processor())


def compare_ratio(left, right):
    h, n = map(int, left.split("/"))
    g, m = map(int, right.split("/"))
    difference = h * m - g * n
    return (difference > 0) - (difference < 0)


def summarize_census(db, bits):
    count = population(bits)
    ordered = " from samples order by gain collate ratio, n"
    quantiles = {}
    for label in ("0.5", "0.9", "0.99", "0.999", "1"):
        offset = math.ceil(Fraction(label) * count) - 1
        n, gain = db.execute("select n,gain" + ordered + " limit 1 offset ?", (offset,)).fetchone()
        quantiles[label] = dict(n=str(n), gain=gain)
    best_n = int(quantiles["1"]["n"])
    winner = reference(best_n, bits - 1)
    if f"{winner.ht}/{best_n}" != quantiles["1"]["gain"]:
        raise ArithmeticError("best gain failed verification")
    max_h, first_n = db.execute(
        "select ht,n from samples order by length(ht) desc,ht desc,n limit 1").fetchone()
    if reference(first_n).ht != int(max_h):
        raise ArithmeticError("maximum peak failed verification")
    unique = db.execute("select count(distinct ht) from samples").fetchone()[0]
    histogram = dict(db.execute("select multiplicity,count(*) from "
                                "(select count(*) as multiplicity from samples group by ht) "
                                "group by multiplicity order by multiplicity"))
    tails = {}
    for exponent in range(4, 13):
        hits = db.execute("select count(*) from samples where gain collate ratio >= ?",
                          (f"{2 ** exponent}/1",)).fetchone()[0]
        tails[exponent] = hits
    # Preselected thresholds. Drop sparse endpoints from the descriptive log-log fit.
    points = [(e, math.log2(h / count)) for e, h in tails.items() if h >= 20]
    fit = None
    if len(points) >= 2:
        slope, intercept = statistics.linear_regression(*zip(*points))
        fit = dict(exponent=-slope, C=2 ** intercept, L_range=[points[0][0], points[-1][0]],
                   within_design_band=0.8 <= -slope <= 1.2)
    return dict(bits=bits, population=count, best=winner.report(), max_ht=max_h,
                min_n_at_max_ht=str(first_n), quantiles=quantiles, unique_peaks=unique,
                peak_multiplicities=histogram, tail_counts=tails, tail_fit=fit)


def census(bits, path, chunk, native=None, audit=True):
    if not 2 <= bits <= 30 or chunk < 1:
        raise ValueError("census requires 2 <= B <= 30 and chunk >= 1")
    config = json.dumps([1, bits, audit, "native" if native else "python"])
    provenance = metadata()
    start = time.perf_counter()
    db = sqlite3.connect(path)
    try:
        # A read-only audit can keep a snapshot while the collector builds its index.
        db.execute("pragma journal_mode=wal")
        db.create_collation("ratio", compare_ratio)
        with db:
            db.execute("create table if not exists config (id integer primary key, settings text)")
            db.execute("insert or ignore into config values (1,?)", (config,))
            if db.execute("select settings from config").fetchone()[0] != config:
                raise ValueError("checkpoint settings differ")
            db.execute("create table if not exists samples "
                       "(n integer primary key, ht text not null, hc text not null, gain text not null)")
            if "hc" not in {col[1] for col in db.execute("pragma table_info(samples)")}:
                # All starts here are odd and >=3: their first T image exceeds n,
                # and each new T maximum is the half-image of a C odd step.
                db.execute("alter table samples add column hc text")
                db.create_function("standard_peak", 1, lambda ht: str(2 * int(ht)))
                db.execute("update samples set hc=standard_peak(ht)")
        step = 2 * chunk
        first = (1 << (bits - 1)) + 1
        last = db.execute("select max(n) from samples").fetchone()[0]
        for low in range(first if last is None else last + 2, 1 << bits, step):
            rows = []
            for n in range(low, min(low + step, 1 << bits), 2):
                orbit = native.checked(n, bits - 1).orbit if native else evaluate(n, bits - 1)
                if not orbit.exact or (audit and orbit != reference(n, bits - 1)):
                    raise ArithmeticError(f"orbit mismatch at {n}")
                rows.append((n, str(orbit.ht), str(orbit.hc), f"{orbit.ht}/{n}"))
            with db:
                db.executemany("insert into samples(n,ht,hc,gain) values (?,?,?,?)", rows)
        if db.execute("select count(*) from samples").fetchone()[0] != population(bits):
            raise ArithmeticError("incomplete block")
        with db:
            db.execute("create index if not exists by_gain on samples(gain collate ratio,n)")
        report = summarize_census(db, bits)
        report.update(metadata=provenance, audited_all=audit, backend="C+fallback" if native else "Python",
                      resumed_after=None if last is None else str(last),
                      invocation_seconds=time.perf_counter() - start)
        return report
    finally:
        db.close()


def benchmark(bits, budget, seed, method, threshold):
    size = population(bits)
    if not 1 <= budget <= size or threshold <= 0 or method not in ("A0", "M1"):
        raise ValueError("invalid search method, threshold or budget")
    started = time.perf_counter()
    rng = random.Random(seed)
    stream = (m1(bits, budget, rng) if method == "M1" else
              (uniform(bits, rng) for _ in range(budget)))
    best = hit = None
    steps = hits = 0
    peaks = {}
    starts = set()
    curve = []
    for i, n in enumerate(stream, 1):
        orbit = evaluate(n, bits - 1)
        steps += orbit.c_steps
        starts.add(n)
        if best is None or orbit.ht * best.n > best.ht * n:
            best = orbit
            improved = True
        else:
            improved = False
        if orbit.ht * threshold.denominator >= n * threshold.numerator:
            hits += 1
            peaks[orbit.ht] = min(n, peaks.get(orbit.ht, n))
            if hit is None:
                hit = dict(evaluations=i, standard_steps=steps, seconds=time.perf_counter() - started)
        if improved or i == budget or i & (i - 1) == 0:
            curve.append(dict(evaluations=i, standard_steps=steps, seconds=time.perf_counter() - started,
                              n=str(best.n), ht=str(best.ht)))
    elapsed = time.perf_counter() - started
    if best != reference(best.n, bits - 1):
        raise ArithmeticError("winner failed independent verification")
    return dict(method=method, seed=seed, curve=curve, best=best.report(), threshold_hit=hit,
                hits=hits, unique_hit_peaks={str(h): str(n) for h, n in sorted(peaks.items())},
                unique_starts=len(starts), evaluations=budget, standard_steps=steps, seconds=elapsed,
                parity_inverse_steps=budget * (bits - 1) if method == "M1" else 0)


def budget_curves(runs):
    """Replay completed evaluations only, on a grid affordable in every trial."""
    output = {}
    for axis in ("evaluations", "standard_steps", "seconds"):
        common = min(run[axis] for run in runs)
        grid = sorted({common * f / 8 if axis == "seconds" else int(common * f // 8)
                       for f in (1, 2, 4, 8)})
        points = []
        for cutoff in grid:
            for method in ("A0", "M1"):
                scores = []
                for run in runs:
                    if run["method"] != method:
                        continue
                    affordable = [p for p in run["curve"] if p[axis] <= cutoff]
                    if affordable:
                        p = affordable[-1]
                        scores.append(math.log2(int(p["ht"])) - math.log2(int(p["n"])))
                scores.sort()
                points.append(dict(budget=cutoff, method=method, trials_with_result=len(scores),
                                   median=statistics.median(scores) if scores else None,
                                   q25=scores[math.ceil(len(scores)*.25)-1] if scores else None,
                                   q75=scores[math.ceil(len(scores)*.75)-1] if scores else None))
        output[axis] = points
    return output


def audit_delta(bits, database, deltas, threshold):
    """Measure S1 capture against completed, stored full orbits."""
    if not deltas or min(deltas) < 0 or threshold <= 0:
        raise ValueError("require nonnegative deltas and positive gain")
    expected = population(bits)
    db = sqlite3.connect(Path(database).resolve().as_uri() + "?mode=ro", uri=True)
    try:
        db.create_collation("ratio", compare_ratio)
        config = json.loads(db.execute("select settings from config").fetchone()[0])
        if config[1] != bits or db.execute("select count(*) from samples").fetchone()[0] != expected:
            raise ValueError("need a completed census for this bit width")
        info = {d: dict(captured=0, lower=0, peak_recovered=0) for d in sorted(set(deltas))}
        positives = 0
        for n, ht in db.execute("select n, ht from samples"):
            true_peak = int(ht)
            positives += true_peak * threshold.denominator >= n * threshold.numerator
            for d, entry in info.items():
                result = screen(n, bits - 1, delta=d)
                if result.observed > true_peak or result.status == "EXACT" and result.observed != true_peak:
                    raise ArithmeticError(f"S1 audit failed at {n}")
                entry["captured"] += result.observed * threshold.denominator >= n * threshold.numerator
                entry["lower"] += result.status == "LOWER"
                entry["peak_recovered"] += result.observed == true_peak
        for entry in info.values():
            entry["capture_rate"] = entry["captured"] / positives if positives else None
        return dict(bits=bits, population=expected, threshold=str(threshold), positives=positives,
                    delta=info, metadata=metadata())
    finally:
        db.close()


def estimate(bits, draws, seed, p, threshold):
    if draws < 1 or threshold <= 0:
        raise ValueError("require positive draws and threshold")
    rng = random.Random(seed)
    start = time.perf_counter()
    weighted_gains, contributions = [], []
    hits = 0
    for _ in range(draws):
        n, w = m2(bits, p, rng)
        h = evaluate(n, bits - 1).ht
        reached = h * threshold.denominator >= n * threshold.numerator
        hits += reached
        weighted_gains.append((Fraction(h, n), float(w)))
        contributions.append(float(w) if reached else 0.0)
    tail = statistics.fmean(contributions)
    total_weight = math.fsum(w for _, w in weighted_gains)
    quantiles = {}
    cumulative = 0.0
    levels = iter((0.50, 0.90, 0.99, 0.999))
    level = next(levels)
    for gain, w in sorted(weighted_gains):
        cumulative += w
        while level is not None and cumulative >= level * total_weight:
            quantiles[str(level)] = str(gain)
            level = next(levels, None)
        if level is None:
            break
    # Each independent mixture draw contributes a value in [0, 10].
    radius = 10 * math.sqrt(math.log(40) / (2 * draws))
    return dict(seed=seed, p=str(p), mixture_uniform="1/10", draws=draws, hits=hits,
                tail_probability=tail, interval95=[max(0, tail-radius), min(1, tail+radius)],
                interval_method="Hoeffding, bounded iid contributions",
                contribution_variance=statistics.variance(contributions) if draws > 1 else None,
                weighted_gain_quantiles=quantiles,
                ess=total_weight**2 / math.fsum(w*w for _, w in weighted_gains),
                seconds=time.perf_counter() - start)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    c = commands.add_parser("census")
    c.add_argument("--database", required=True)
    c.add_argument("--chunk", type=int, default=4096)
    c.add_argument("--native", help="path to compiled orbit shared library")
    c.add_argument("--no-audit", action="store_true", help="skip per-start independent verification")
    b = commands.add_parser("bench")
    e = commands.add_parser("estimate")
    a = commands.add_parser("audit-delta")
    a.add_argument("--database", required=True)
    a.add_argument("--deltas", type=int, nargs="+", default=[4, 8, 12])
    a.add_argument("--gain", type=Fraction, required=True)
    for sub in (b, e):
        sub.add_argument("--budget", type=int, default=256)
        sub.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
        sub.add_argument("--gain", required=True, type=Fraction, help="fixed H_T/n threshold")
    for sub in (c, b, e, a):
        sub.add_argument("--bits", type=int, required=True)
        sub.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.command == "census":
        report = census(args.bits, args.database, args.chunk,
                        Native(args.native) if args.native else None, not args.no_audit)
    elif args.command == "audit-delta":
        report = audit_delta(args.bits, args.database, args.deltas, args.gain)
    else:
        config = dict(bits=args.bits, budget=args.budget, threshold=str(args.gain),
                      seeds=args.seeds, metadata=metadata())
        if args.command == "bench":
            runs = [benchmark(args.bits, args.budget, seed, method, args.gain)
                    for seed in args.seeds for method in ("A0", "M1")]
            summary = {}
            for method in ("A0", "M1"):
                group = [r for r in runs if r["method"] == method]
                scores = sorted(r["best"]["L"] for r in group)
                summary[method] = dict(median_best_L=statistics.median(scores),
                                       q25=scores[math.ceil(len(scores)*.25)-1],
                                       q75=scores[math.ceil(len(scores)*.75)-1],
                                       trials_hitting=sum(r["threshold_hit"] is not None for r in group))
            report = dict(**config, runs=runs, summary=summary, common_budget_curves=budget_curves(runs))
        else:
            report = dict(**config, estimates=[estimate(args.bits, args.budget, seed, p, args.gain)
                          for seed in args.seeds for p in (Fraction(3, 4), Fraction(17, 20))])
    payload = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(payload, encoding="utf-8")
    else:
        print(payload, end="")


if __name__ == "__main__":
    main()
