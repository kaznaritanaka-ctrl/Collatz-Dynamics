"""Optional C23 exact evaluator. Any overflow restarts in Python integers."""
import ctypes
import os
from dataclasses import dataclass

from .trajectory import Orbit, evaluate, parameters

Word = ctypes.c_uint64
MASK = (1 << 64) - 1


@dataclass(frozen=True)
class Checked:
    orbit: Orbit
    backend: str


class Native:
    def __init__(self, path):
        self.lib = ctypes.CDLL(os.path.abspath(path))
        self.kernel = self.lib.collatz_orbit
        pointer = ctypes.POINTER(Word)
        self.kernel.argtypes = [pointer, ctypes.c_size_t, Word, Word, pointer, pointer]
        self.kernel.restype = ctypes.c_int

    def checked(self, n, k=0, limit=None):
        parameters(n, k, limit)
        if n.bit_length() <= 576 and k <= MASK and (limit is None or limit <= MASK):
            words = 1 if n.bit_length() <= 64 else 9
            data = (Word * words)(*((n >> (64 * i)) & MASK for i in range(words)))
            out = (Word * (5 * words))()
            stats = (Word * 7)()
            rc = self.kernel(data, words, k, MASK if limit is None else limit, out, stats)
            if rc == 0:
                ht, hc, x, prefix, tail = (
                    sum(out[row * words + i] << (64 * i) for i in range(words))
                    for row in range(5))
                pt, pc, t, c, sigma, odds, exact = stats
                orbit = Orbit(n, ht, hc, pt, pc, t, c, sigma or None, min(t, k),
                              odds, x, prefix, tail, bool(exact))
                return Checked(orbit, f"c{64 * words}")
            if rc != 1:
                raise RuntimeError(f"unexpected C return code {rc}")
        return Checked(evaluate(n, k, limit), "python-fallback")
