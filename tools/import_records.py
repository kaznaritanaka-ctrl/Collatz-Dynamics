"""Regenerate path_records.tsv from the OEIS A006884 b-file supplied as argv[1]."""
import csv
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from collatz.trajectory import reference


def main():
    starts = []
    for line in Path(sys.argv[1]).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        index, n = map(int, line.split())
        if n < 1 << 71:
            if index != len(starts) + 1:
                raise ValueError("non-contiguous source list")
            starts.append(n)
    if len(starts) != 98 or starts[-1] != 2358909599867980429759:
        raise ValueError("unexpected source coverage")
    rows = []
    last = 0
    for n in starts + [2745951154258759552159, 6232842273168798781471]:
        result = reference(n)
        if result.hc <= last:
            raise ValueError("record peaks must strictly increase")
        last = result.hc
        status = "verified_range" if n < 1 << 71 else "reported_only"
        rows.append((n, result.hc, result.ht, status))
    with (ROOT / "collatz/path_records.tsv").open("w", encoding="ascii", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("n", "hc", "ht", "status"))
        writer.writerows(rows)


if __name__ == "__main__":
    main()
