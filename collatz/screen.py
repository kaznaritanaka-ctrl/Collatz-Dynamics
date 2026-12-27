"""Reference implementation of the v1.0 tail stop rules; peaks are integers."""
import csv
from bisect import bisect_right
from dataclasses import dataclass
from pathlib import Path

from .trajectory import evaluate


class RecordBounds:
    """Cumulative shortened-map envelope on [1, 2**71), from standard records."""
    def __init__(self):
        path = Path(__file__).with_name("path_records.tsv")
        with path.open(encoding="ascii") as file:
            verified = [r for r in csv.DictReader(file, delimiter="\t") if r["status"] == "verified_range"]
        self.starts = [int(r["n"]) for r in verified]
        self.standard = [int(r["hc"]) for r in verified]

    def peak(self, x):
        if not 1 <= x < 1 << 71:
            return None
        # The initial value can dominate, especially at 1 and 2.
        return max(x, self.standard[bisect_right(self.starts, x) - 1] // 2)


@dataclass(frozen=True)
class Screened:
    status: str
    observed: int
    tail_steps: int


def screen(n, k, delta=None, threshold=None, bounds=None):
    if delta is not None and delta < 0:
        raise ValueError("delta must be nonnegative")
    if (threshold is None) != (bounds is None):
        raise ValueError("supply both the gain threshold and record bounds")
    prefix = evaluate(n, k, limit=k)
    y = prefix.x
    observed = prefix.ht
    floor = y >> delta if delta is not None else 0
    steps = 0
    while y != 1:
        if bounds is not None:
            bound = bounds.peak(y)
            if bound is not None and max(observed, bound) * threshold.denominator < n * threshold.numerator:
                return Screened("BOUNDED", observed, steps)
        if y < floor:
            return Screened("LOWER", observed, steps)
        if y & 1:
            u = y + 1
            length = (u & -u).bit_length() - 1
            y = (u >> length) * 3 ** length - 1
            observed = max(observed, y)
        else:
            length = (y & -y).bit_length() - 1
            y >>= length
        steps += length
    return Screened("EXACT", observed, steps)
