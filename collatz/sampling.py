"""Candidate streams for the fixed-width odd block. M2 samples with replacement."""
from fractions import Fraction
from itertools import combinations
from math import comb

from .parity import inverse


def population(bits):
    if bits < 2:
        raise ValueError("odd blocks require B >= 2")
    return 1 << (bits - 2)


def uniform(bits, rng):
    return (1 << (bits - 1)) + 2 * rng.randrange(population(bits)) + 1


def odd_start(parity):
    r, _, _ = inverse(parity)
    return (1 << len(parity)) + r


def unrank(size, count, rank):
    """Lexicographic combination of count positions in 1..size."""
    if not 0 <= rank < comb(size, count):
        raise ValueError("rank outside layer")
    result = []
    for pos in range(1, size + 1):
        if not count:
            break
        block = comb(size - pos, count - 1)
        if rank < block:
            result.append(pos)
            count -= 1
        else:
            rank -= block
    return tuple(result)


def random_ranks(size, take, rng):
    """Lazy partial Fisher-Yates, including layers larger than sys.maxsize."""
    moved = {}
    for last in range(size - 1, size - take - 1, -1):
        slot = rng.randrange(last + 1)
        rank = moved.get(slot, slot)
        moved[slot] = moved.get(last, last)
        moved.pop(last, None)
        yield rank


def m1(bits, budget, rng):
    if not 0 <= budget <= population(bits):
        raise ValueError("M1 budget exceeds the block or is negative")
    k = bits - 1
    for d in range(k):
        if not budget:
            break
        size = comb(k - 1, d)
        take = min(budget, size)
        if take == size:
            choices = combinations(range(1, k), d)
        else:
            choices = (unrank(k - 1, d, rank) for rank in random_ranks(size, take, rng))
        for even_positions in choices:
            parity = [1] * k
            for i in even_positions:
                parity[i] = 0
            yield odd_start(parity)
        budget -= take


def weight(k, s, p):
    """Uniform mass divided by the full mixture proposal, conditional on v0=1."""
    base = Fraction(1, 2 ** (k - 1))
    tilted = p ** (s - 1) * (1 - p) ** (k - s)
    return base / ((base + 9 * tilted) / 10)


def m2(bits, p, rng):
    population(bits)
    if p not in (Fraction(3, 4), Fraction(17, 20)):
        raise ValueError("use p=0.75 or 0.85")
    draw_p = Fraction(1, 2) if rng.randrange(10) == 0 else p
    parity = [1] + [int(rng.randrange(draw_p.denominator) < draw_p.numerator)
                    for _ in range(bits - 2)]
    return odd_start(parity), weight(bits - 1, sum(parity), p)
