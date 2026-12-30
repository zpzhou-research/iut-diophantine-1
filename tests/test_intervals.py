"""Small, independent checks of the bounds used in Theorem 3.2."""

import unittest
from array import array
from decimal import Decimal, localcontext
from fractions import Fraction
from math import ceil

from src.averaged_intervals import alpha_upper, prime_slice
from src.interval_bounds import check_row, summarize
from src.interval_math import RATIO_SCALE, SCALE, ceil_div, endpoint, log_bounds
from src.local_intervals import AUXILIARY, joint_bound, kappa, local_bounds, state_bound
from src.local_volumes import alpha, prime
from src.rational_bounds import ln


class IntervalEstimates(unittest.TestCase):
    def test_ceiling_on_both_sides_of_zero(self):
        for value in range(-12, 13):
            self.assertEqual(ceil_div(value, 5), ceil(Fraction(value, 5)))

    def test_log_enclosures(self):
        # Compare the integer series with the much narrower Decimal enclosure.
        for n in (1, 2, 7, 180, 500, 1000, 3 * 10**13):
            with self.subTest(n=n):
                lower, upper = log_bounds(n)
                left, right = ln(n)
                if n == 1:
                    left = right = 0
                self.assertLessEqual(lower, SCALE * left)
                self.assertGreaterEqual(upper, SCALE * right)

    def test_shared_state(self):
        # At p = 89 the local preferences differ across the auxiliary primes.
        good = [state_bound(ell, 89, 0) for ell in AUXILIARY]
        bad = [state_bound(ell, 89, 1) for ell in AUXILIARY]
        self.assertGreater(sum(map(max, good, bad)), max(sum(good), sum(bad)))
        self.assertEqual(joint_bound(89, 10), sum(bad) - 10)
        self.assertEqual(joint_bound(89, 30), sum(good))

    def test_local_constants(self):
        self.assertEqual(AUXILIARY, tuple(p for p in range(17, 90) if prime(p)))
        # The first prime above 3 * 89 + 1 contributes in neither state.
        for ell in AUXILIARY:
            for delta in (0, 1):
                self.assertEqual(state_bound(ell, 269, delta), 0)
        a10, c10 = local_bounds(10)
        a30, c30 = local_bounds(30)
        self.assertEqual(a10, ceil(SCALE * (10 + sum(map(alpha, AUXILIARY)))))
        self.assertEqual(a30 - a10, 20 * SCALE)
        self.assertLess(c30, c10)
        # Recompute C using high-precision upper endpoints for the logarithms.
        for d, scaled in ((10, c10), (30, c30)):
            c = 3 * sum(map(kappa, AUXILIARY)) * ln(Fraction(22, 7))[1]
            c += sum(joint_bound(p, d) * ln(p)[1] for p in range(2, 269) if prime(p))
            self.assertLessEqual(c * SCALE, scaled)
            self.assertLess(scaled, (c + Fraction(1, 10000)) * SCALE)

    def test_prime_cutoffs(self):
        primes = array("I", (p for p in range(17, 151) if prime(p)))
        # At L = 4 * 17^2 the strict lower cutoff excludes 17 itself.
        for left in (1000, 1155, 1156, 1200):
            i, j = prime_slice(primes, left)
            lo, hi = ln(left)
            for bound in (lo, hi):
                expected = [p for p in primes if 4 * p * p > left and p * p <= left * bound]
                self.assertEqual(list(primes[i:j]), expected)

    def test_alpha_rounding(self):
        for ell in (17, 397, 401, 199999, 200003, 29628757):
            self.assertEqual(alpha_upper(ell), ceil(SCALE * alpha(ell)))

    def test_omission_condition(self):
        # 2 * 17 * 19 * log(17) - log(2) lies between 1829 and 1830.
        # Small synthetic A and C keep both endpoint tests well below target.
        check_row(1000, 1829, 17, 19, 89, 18, 0, 0)
        with self.assertRaises(AssertionError):
            check_row(1000, 1830, 17, 19, 89, 18, 0, 0)

    def test_endpoint_rounding(self):
        with localcontext() as ctx:
            ctx.prec = 45
            x = Decimal(10**6)
            y = Decimal(18000)
            ratios = [y / (x * x.ln()).sqrt(), y / x.sqrt() - (3 * x.ln()).sqrt()]
            for upper, ratio in zip(endpoint(18000, 1, 10**6), ratios):
                self.assertGreater(upper, ratio * RATIO_SCALE)
                self.assertLess(upper, ratio * RATIO_SCALE + 10)
        with self.assertRaises(AssertionError):
            endpoint(19000, 1, 10**6)  # second ratio exceeds 12
        with self.assertRaises(AssertionError):
            endpoint(184, 1, 180)  # first ratio exceeds 6

    def test_missing_interval_rejected(self):
        rows = [
            {"L": 180, "U": 500, "endpoints": [[1, 1], [1, 1]]},
            {"L": 501, "U": 1000, "endpoints": [[1, 1], [1, 1]]},
        ]
        with self.assertRaises(AssertionError):
            summarize(rows, 180, 1000, 2, (2, 2))
