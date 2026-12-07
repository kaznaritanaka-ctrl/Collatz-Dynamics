"""Integer orbit measurements. Both maps stop at the first visit to one."""
from dataclasses import asdict, dataclass
from math import log, log1p, log2


def log_ratio(a, b):
    """Keep precision near one and avoid float overflow on distant integers."""
    if b <= 2 * a and a <= 2 * b:
        return log1p((a - b) / b) / log(2)
    return log2(a) - log2(b)


@dataclass(frozen=True)
class Orbit:
    n: int
    ht: int
    hc: int
    peak_t_step: int
    peak_c_step: int
    t_steps: int
    c_steps: int
    sigma: int | None
    prefix_steps: int
    prefix_odds: int
    x: int
    prefix_peak: int
    tail_peak: int
    exact: bool

    def report(self):
        values = {key: str(value) if type(value) is int else value
                  for key, value in asdict(self).items()}
        values.update(status="EXACT" if self.exact else "LOWER",
                      tau=str(self.c_steps) if self.exact else None,
                      L=log_ratio(self.ht, self.n),
                      E=log_ratio(self.ht, self.prefix_peak) if self.exact else None,
                      F=log_ratio(self.tail_peak, self.x) if self.exact else None,
                      h=log_ratio(self.x, self.n),
                      h_model=self.prefix_odds * log2(3) - self.prefix_steps)
        return values


def parameters(n, k, limit):
    if n < 1 or k < 0 or (limit is not None and limit < 0):
        raise ValueError("require n >= 1, k >= 0 and a nonnegative T-step cap")


def reference(n, k=0, limit=None):
    """One standard step at a time. Odd images are intermediate C-only states."""
    parameters(n, k, limit)
    value = ht = hc = x = prefix_peak = tail_peak = n
    c = t = peak_c = peak_t = odds = 0
    sigma = None
    intermediate = False
    while value != 1 and (limit is None or t < limit):
        if value & 1:
            value = 3 * value + 1
            intermediate = True
            odds += t < k
        else:
            value //= 2
            intermediate = False
        c += 1
        if value > hc:
            hc, peak_c = value, c
        if sigma is None and value < n:
            sigma = c
        if intermediate:
            continue
        t += 1
        if value > ht:
            ht, peak_t = value, t
        if t <= k:
            x = tail_peak = value
            prefix_peak = ht
        else:
            tail_peak = max(tail_peak, value)
    return Orbit(n, ht, hc, peak_t, peak_c, t, c, sigma, min(k, t),
                 odds, x, prefix_peak, tail_peak, value == 1)


def evaluate(n, k=0, limit=None):
    """Shortened steps, restoring standard peaks including the odd intermediate."""
    parameters(n, k, limit)
    y = ht = hc = x = prefix_peak = tail_peak = n
    t = c = peak_t = peak_c = odds = 0
    sigma = None
    while y != 1 and (limit is None or t < limit):
        odd = y & 1
        if odd:
            intermediate = 3 * y + 1
            if intermediate > hc:
                hc, peak_c = intermediate, c + 1
            y = intermediate >> 1
        else:
            y >>= 1
        t += 1
        c += 1 + odd
        if y > ht:
            ht, peak_t = y, t
        if y < n and sigma is None:
            sigma = c
        if t <= k:
            x = tail_peak = y
            prefix_peak = ht
            odds += odd
        else:
            tail_peak = max(tail_peak, y)
    return Orbit(n, ht, hc, peak_t, peak_c, t, c, sigma, min(k, t),
                 odds, x, prefix_peak, tail_peak, y == 1)
