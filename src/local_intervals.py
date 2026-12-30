"""Theorem 3.2 on [180, 500] and [500, 1000].

At a fixed p the indicator delta = 1_{p divides N} is the same for all
auxiliary primes. Sum the bounds for each state before taking the maximum.
"""

from fractions import Fraction

from .interval_math import SCALE, ceil_div, log_hi, log_lo, primes_up_to
from .local_volumes import alpha, local_coefficient, ramification_indices

AUXILIARY = tuple(p for p in primes_up_to(89) if p >= 17)
LOCAL = ((180, 500, 30), (500, 1000, 10))


def kappa(ell: int) -> Fraction:
    return Fraction(ell * (ell + 5), ell**2 + ell - 12)


def state_bound(ell: int, p: int, delta: int) -> Fraction:
    """F_{ell,p}(delta), with the maximum over e taken for fixed delta."""
    indices = ramification_indices(ell, p)[delta]
    largest = max(local_coefficient(ell, p, e, delta) for e in indices)
    return 3 * kappa(ell) * largest


def joint_bound(p: int, d: int) -> Fraction:
    """Coefficient of log(p) in C. Charge d once, only when p divides N."""
    good = sum(state_bound(ell, p, 0) for ell in AUXILIARY)
    multiplicative = sum(state_bound(ell, p, 1) for ell in AUXILIARY)
    return max(good, multiplicative - d)


def local_bounds(d: int) -> tuple[int, int]:
    """Return ceilings of SCALE times upper bounds for A and C in Lemma 3.1."""
    a = d + sum(alpha(ell) for ell in AUXILIARY)
    log_pi_upper = log_hi(22) - log_lo(7)
    c_scaled = 3 * sum(kappa(ell) for ell in AUXILIARY) * log_pi_upper
    for p in primes_up_to(3 * AUXILIARY[-1] + 1):
        coefficient = joint_bound(p, d)
        assert coefficient >= 0
        c_scaled += coefficient * log_hi(p)
    return (
        ceil_div(a.numerator * SCALE, a.denominator),
        ceil_div(c_scaled.numerator, c_scaled.denominator),
    )
