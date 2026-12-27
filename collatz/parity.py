"""Invert an algebraic T-prefix (including after 1) on a residue class."""
from itertools import groupby


def bit_states(bits):
    r, x, power = 0, 0, 1
    for j, odd in enumerate(bits):
        if odd not in (0, 1):
            raise ValueError("parity must be zero or one")
        b = (x & 1) ^ odd
        r += b << j
        z = x + b * power
        x = (3 * z + 1 if odd else z) >> 1
        if odd:
            power *= 3
        yield r, x, power


def inverse(bits):
    state = (0, 0, 1)
    for state in bit_states(bits):
        pass
    return state


def extend(state, odd, length):
    """Append one homogeneous run to (residue, length, affine value, power)."""
    r, j, x, power = state
    if odd not in (0, 1) or length < 0:
        raise ValueError("invalid parity run")
    modulus = 1 << length
    u = x + odd
    beta = (-u * pow(power, -1, modulus)) % modulus
    x = (u + beta * power) >> length
    if odd:
        multiplier = 3 ** length
        x = multiplier * x - 1
        power *= multiplier
    return r + (beta << j), j + length, x, power


def run_inverse(bits):
    state = (0, 0, 0, 1)
    for odd, run in groupby(bits):
        state = extend(state, odd, sum(1 for _ in run))
    r, _, x, power = state
    return r, x, power


def dfs_layer(k, d):
    """Generate (n, algebraic endpoint) sharing run states in a complete layer."""
    if not 0 <= d < k:
        raise ValueError("require 0 <= d < k")

    def walk(state, remaining):
        j = state[1]
        if not remaining:
            r, _, x, power = extend(state, 1, k - j)
            yield (1 << k) + r, x + power
            return
        for position in range(j, k - remaining + 1):
            before = extend(state, 1, position - j)
            yield from walk(extend(before, 0, 1), remaining - 1)

    yield from walk(extend((0, 0, 0, 1), 1, 1), d)
