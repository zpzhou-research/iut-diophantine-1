"""Small checks that can be compared with the formulas by hand."""

import unittest
from fractions import Fraction
from math import isqrt

from src.fermat_search import count_powers, iroot
from src.height_bounds import valuation_limit
from src.local_volumes import local_coefficient, states
from src.rational_bounds import printed, scale


class LocalEstimates(unittest.TestCase):
    def test_negative_multiplier_reverses_endpoints(self):
        interval = scale(-2, (Fraction(1, 7), Fraction(2, 3)))
        self.assertEqual(interval, (Fraction(-4, 3), Fraction(-2, 7)))
        self.assertEqual(printed(interval, digits=2), ["-1.34", "-0.28"])

    def test_restriction_at_two(self):
        # Remark 2.7.1 changes only the good indices at 2.
        good = {(e, 0) for e in range(2, 49, 2) if 48 % e == 0}
        bad = {(2, 1), (6, 1), (22, 1), (66, 1)}
        self.assertEqual(set(states(11, 2, restricted=False)), good | bad)
        self.assertEqual(set(states(11, 2, restricted=True)), {(2, 0)} | bad)

    def test_local_coefficient_at_two(self):
        # For p = e = 2, d = A = 3/2 and B = 0. The five terms
        # 3j + 2 sum to 55, giving 4 * 55 / (16 * 5) before correction.
        self.assertEqual(local_coefficient(11, 2, 2, 0), Fraction(11, 4))
        self.assertEqual(local_coefficient(11, 2, 2, 1), Fraction(25, 12))

    def test_valuation_cutoff(self):
        # 2v log(p) < 10 iff p^v <= 148, since 148 < exp(5) < 149.
        for p, expected in [(2, 7), (3, 4), (5, 3), (11, 2), (149, 0)]:
            with self.subTest(p=p):
                self.assertEqual(valuation_limit(p, 10), expected)


class PerfectPowers(unittest.TestCase):
    def test_root_at_a_large_ninth_power(self):
        base = 2**26 + 3
        power = base**9
        self.assertEqual(iroot(power - 1, 9), base - 1)
        self.assertEqual(iroot(power, 9), base)
        self.assertEqual(iroot(power + 1, 9), base)

    def test_distinct_powers_at_band_boundaries(self):
        # Count by direct enumeration. For instance, 64 = 2^6 = 4^3 = 8^2
        # must be counted once even if all three exponents are allowed.
        for minimum in (2, 3, 9):
            powers = set()
            for base in range(2, isqrt(4097) + 1):
                value = base**minimum
                while value <= 4097:
                    powers.add(value)
                    value *= base
            for limit in (63, 64, 65, 511, 512, 513, 4095, 4096, 4097):
                with self.subTest(minimum=minimum, limit=limit):
                    expected = sum(value <= limit for value in powers)
                    self.assertEqual(count_powers(limit, minimum), expected)
