from fractions import Fraction
from contextlib import closing
from pathlib import Path
import sqlite3
import tempfile
import unittest

from collatz.experiments import audit_delta, benchmark, budget_curves, census, compare_ratio, estimate
from collatz.trajectory import reference


class Experiments(unittest.TestCase):
    def test_census_checkpoint_and_quantiles(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "block.sqlite"
            first = census(9, path, 11)
            with closing(sqlite3.connect(path)) as db, db:
                db.create_collation("ratio", compare_ratio)
                self.assertEqual(db.execute("select hc from samples where n=257").fetchone()[0],
                                 str(reference(257).hc))
                db.execute("alter table samples drop column hc")  # original checkpoint schema
                db.execute("delete from samples where n > 367")
            with closing(sqlite3.connect(path)) as reader:
                reader.create_collation("ratio", compare_ratio)
                reader.execute("begin")
                snapshot = reader.execute("select count(*) from samples").fetchone()
                resumed = census(9, path, 5)
                self.assertEqual(reader.execute("select count(*) from samples").fetchone(), snapshot)
                reader.rollback()
                for n, hc in reader.execute("select n,hc from samples"):
                    self.assertEqual(int(hc), reference(n).hc)
            self.assertEqual(first["quantiles"], resumed["quantiles"])
            self.assertEqual(resumed["resumed_after"], "367")
            scores = sorted(Fraction(reference(n).ht, n) for n in range(257, 512, 2))
            self.assertEqual(Fraction(first["quantiles"]["0.5"]["gain"]), scores[63])
            self.assertEqual(Fraction(first["quantiles"]["1"]["gain"]), scores[-1])
            with self.assertRaises(ValueError):
                census(8, path, 1)
            audit = audit_delta(9, path, [2, 8], Fraction(10))
            self.assertEqual(audit["positives"], sum(g >= 10 for g in scores))
            self.assertLessEqual(audit["delta"][2]["captured"], audit["delta"][8]["captured"])

    def test_benchmarks_and_estimator(self):
        runs = [benchmark(12, 137, 42, method, Fraction(12)) for method in ("A0", "M1")]
        for run in runs:
            self.assertEqual(run["curve"][-1]["standard_steps"], run["standard_steps"])
            self.assertEqual(run["curve"][-1]["evaluations"], 137)
            if run["threshold_hit"]:
                self.assertLessEqual(run["threshold_hit"]["standard_steps"], run["standard_steps"])
            peak = run["best"]
            self.assertEqual(reference(int(peak["n"])).ht, int(peak["ht"]))
        self.assertEqual(runs[1]["unique_starts"], 137)
        self.assertEqual(set(budget_curves(runs)), {"evaluations", "standard_steps", "seconds"})
        report = estimate(2, 10, 0, Fraction(3, 4), Fraction(1))
        self.assertEqual(report["tail_probability"], 1)
        self.assertEqual(report["ess"], 10)
        self.assertEqual(set(report["weighted_gain_quantiles"].values()), {"8/3"})
