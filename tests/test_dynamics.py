import math
import os
import random
import unittest
from fractions import Fraction
from itertools import combinations, product

from collatz.native import Native
from collatz.parity import bit_states, dfs_layer, inverse, run_inverse
from collatz.sampling import m1, m2, random_ranks, unrank, weight
from collatz.screen import RecordBounds, screen
from collatz.trajectory import evaluate, reference


class Dynamics(unittest.TestCase):
    def test_known_orbits(self):
        r = reference(27, 4)
        self.assertEqual((r.hc, r.ht, r.c_steps, r.t_steps, r.sigma), (9232, 4616, 111, 70, 96))
        self.assertEqual((r.peak_c_step, r.peak_t_step), (77, 45))
        self.assertEqual((r.x, r.prefix_peak, r.tail_peak), (47, 62, 4616))
        for fn in (evaluate, reference):
            one = fn(1, 8, 0)
            self.assertTrue(one.exact)
            self.assertEqual((one.ht, one.hc, one.sigma, one.c_steps), (1, 1, None, 0))
            self.assertEqual(fn(8).hc, 8)
            self.assertEqual(fn(2, 12).report()["F"], 0)
            partial = fn(3, 1, 1)
            self.assertEqual((partial.hc, partial.ht, partial.c_steps), (10, 5, 2))
            self.assertIsNone(partial.report()["tau"])
            self.assertEqual(partial.report()["status"], "LOWER")
            for args in ((0,), (1, -1), (1, 0, -1)):
                with self.assertRaises(ValueError):
                    fn(*args)

    def test_differential(self):
        for n in range(1, 8192):
            k = n.bit_length() - 1
            self.assertEqual(reference(n, k), evaluate(n, k))
        rng = random.Random(341)
        for _ in range(512):
            n = rng.getrandbits(rng.randint(1, 256)) or 1
            k = rng.randrange(260)
            cap = rng.choice([None, 0, 1, k, rng.randrange(200)])
            self.assertEqual(reference(n, k, cap), evaluate(n, k, cap))

    def test_inverse_all_residues(self):
        for k in range(10):
            seen = set()
            for v in product((0, 1), repeat=k):
                r, x, power = inverse(v)
                self.assertEqual((r, x, power), run_inverse(v))
                y = r
                for bit in v:
                    self.assertEqual(y & 1, bit)
                    y = (3*y+1 if bit else y) // 2
                self.assertEqual(y, x)
                seen.add(r)
            self.assertEqual(seen, set(range(1 << k)))

    def test_ten_thousand_prefixes_and_affine_identity(self):
        rng = random.Random(20261208)
        for i in range(10000):
            k = rng.randrange(1, 256)
            v = [1] + [rng.getrandbits(1) for _ in range(k-1)]
            r, x, power = inverse(v)
            self.assertEqual((r, x, power), run_inverse(v))
            n = r + ((1 if i % 2 == 0 else rng.getrandbits(16)) << k)
            y = n
            for j, (_, offset, scale) in enumerate(bit_states(v), 1):
                self.assertEqual(y & 1, v[j-1])
                y = (3*y+1 if y & 1 else y) >> 1
                self.assertEqual(y, offset + scale * (n >> j))
        for v in ([1]*255, [1]+[0]*254, [1,0]*127+[0]):
            self.assertEqual(inverse(v), run_inverse(v))

    def test_layers_and_rank_order(self):
        for k in range(1, 10):
            expected = []
            for d in range(k):
                layer = list(dfs_layer(k, d))
                sets = list(combinations(range(1, k), d))
                self.assertEqual([unrank(k-1, d, i) for i in range(len(sets))], sets)
                self.assertEqual(len(layer), math.comb(k-1, d))
                for (n, endpoint), positions in zip(layer, sets):
                    y = n
                    for j in range(k):
                        self.assertEqual(y & 1, int(j not in positions))
                        y = (3*y+1 if y & 1 else y) >> 1
                    self.assertEqual(endpoint, y)
                expected.extend(n for n, _ in layer)
            self.assertEqual(set(expected), set(range((1 << k)+1, 1 << (k+1), 2)))
            self.assertEqual(expected, list(m1(k+1, len(expected), random.Random(0))))
        self.assertEqual(len(set(random_ranks(1 << 130, 500, random.Random(7)))), 500)
        a, b = [list(m1(20, 32, random.Random(i))) for i in (0, 1)]
        self.assertEqual(len(set(a)), 32)
        self.assertEqual(a[:19], b[:19])
        self.assertNotEqual(a[19:], b[19:])

    def test_mixture_mass_and_unbiased_law(self):
        for k in range(1, 9):
            for p in (Fraction(3, 4), Fraction(17, 20)):
                mass = weighted = Fraction(0)
                for bits in product((0, 1), repeat=k-1):
                    ones = sum(bits)
                    target = Fraction(1, 2**(k-1))
                    q = target / 10 + Fraction(9, 10) * p**ones * (1-p)**(k-1-ones)
                    w = weight(k, ones+1, p)
                    self.assertEqual(q*w, target)
                    mass += q
                    weighted += q*w
                self.assertEqual((mass, weighted), (1, 1))
        rng = random.Random(81)
        for _ in range(100):
            n, w = m2(200, Fraction(17, 20), rng)
            self.assertEqual((n.bit_length(), n & 1), (200, 1))
            self.assertTrue(0 < w <= 10)

    def test_bounds_and_cutoff_audits(self):
        bounds = RecordBounds()
        self.assertIsNone(bounds.peak(1 << 71))
        self.assertIsNone(bounds.peak(0))
        highest = 0
        statuses = set()
        for n in range(1, 4097):
            full = reference(n)
            highest = max(highest, full.ht)
            self.assertEqual(bounds.peak(n), highest)
            for threshold in (Fraction(100), Fraction(full.ht, n)):
                bounded = screen(n, 3, threshold=threshold, bounds=bounds)
                statuses.add(bounded.status)
                if bounded.status == "BOUNDED":
                    self.assertLess(Fraction(full.ht, n), threshold)
                else:
                    self.assertEqual(full.ht, bounded.observed)
            fast = screen(n, 3, delta=1)
            statuses.add(fast.status)
            self.assertLessEqual(fast.observed, full.ht)
            if fast.status == "EXACT":
                self.assertEqual(fast.observed, full.ht)
        self.assertEqual(statuses, {"EXACT", "LOWER", "BOUNDED"})

    @unittest.skipUnless(os.environ.get("COLLATZ_NATIVE"), "set COLLATZ_NATIVE to test compiled C")
    def test_native_widths_fallback_and_caps(self):
        native = Native(os.environ["COLLATZ_NATIVE"])
        for n in range(1, 4096):
            self.assertEqual(native.checked(n, 11).orbit, reference(n, 11))
        rng = random.Random(303)
        for bits in (32, 64, 65, 128, 256, 575, 576, 577):
            for _ in range(12):
                n = rng.getrandbits(bits) | 1 << (bits-1)
                for limit in (0, 5, None):
                    self.assertEqual(native.checked(n, bits-1, limit).orbit, reference(n, bits-1, limit))
        self.assertEqual(native.checked(1 << 120).backend, "c576")
        for n in ((1 << 64)-1, (1 << 576)-1, 1 << 600):
            self.assertEqual(native.checked(n, limit=2).backend, "python-fallback")
