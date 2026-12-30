"""Theorem 3.2, 1000 <= H <= 3*10^13. Average over auxiliary primes.

Each interval uses a contiguous slice of the same prime list. Tabulate
prefix sums of alpha_ell and Vol(R_ell) once, then subtract two entries
to obtain upper bounds for the two sums on that slice.
"""

from array import array
from bisect import bisect_right
from fractions import Fraction
from math import isqrt
from typing import NamedTuple

from .interval_math import (
    SCALE,
    ceil_div,
    log_hi,
    log_lo,
    primes_up_to,
)
from .local_volumes import local_coefficient, states

PRIME_LIMIT = 36_000_000  # checked against the upper cutoff on every row
DIRECT_VOLUME_LIMIT = 401
F2_LIMIT = 200_000


class PrimeSums(NamedTuple):
    """Entry i in a sum array covers exactly primes[:i]."""

    primes: array
    alpha_scaled: array
    volume_tenths: array


def prime_slice(primes: array, left: int) -> tuple[int, int]:
    """Find exactly sqrt(L)/2 < ell <= sqrt(L log L)."""
    lower = isqrt(left // 4)
    upper_lo = isqrt(left * log_lo(left) // SCALE)
    upper_hi = isqrt(left * log_hi(left) // SCALE)
    # Even if the two integer cutoffs differ, no prime may lie between them.
    assert left >= 1000 and lower >= 13  # the next prime is at least 17
    assert upper_hi <= primes[-1]
    start = bisect_right(primes, lower)
    stop = bisect_right(primes, upper_lo)
    assert stop == bisect_right(primes, upper_hi), ("ambiguous cutoff", left)
    assert stop - start >= 3
    return start, stop


def build_prime_sums() -> PrimeSums:
    """Tabulate the two upper bounds, using integer addition before storage."""
    small_primes = list(primes_up_to(3 * F2_LIMIT))
    caps = {
        ell: small_volume_tenths(ell, small_primes)
        for ell in small_primes
        if 17 <= ell < DIRECT_VOLUME_LIMIT
    }
    caps.update(verify_f2(small_primes))
    primes = array("I")
    alpha_scaled = array("q", [0])
    volume_tenths = array("q", [0])
    for ell in primes_up_to(PRIME_LIMIT):
        if ell < 17:
            continue
        # From 200000 on, Lemma 2.8 and Proposition 2.9 give Vol(R_ell) < 1.51 ell.
        cap = caps[ell] if ell < F2_LIMIT else ceil_div(151 * ell, 10)
        primes.append(ell)
        volume_tenths.append(volume_tenths[-1] + cap)
        alpha_scaled.append(alpha_scaled[-1] + alpha_upper(ell))
    return PrimeSums(primes, alpha_scaled, volume_tenths)


def alpha_upper(ell: int) -> int:
    """Round the coefficient in Proposition 2.7 upwards at scale SCALE."""
    return ceil_div((20 * ell + 28) * SCALE, ell**2 + ell - 12)


def small_volume_tenths(ell: int, primes: list[int]) -> int:
    """Bound 10 Vol(R_ell) from above using (1.17) and pi < 22/7."""
    total = Fraction(log_hi(22) - log_lo(7))
    for p in primes:
        if p > 3 * ell + 1:
            break
        b2 = max(
            local_coefficient(ell, p, e, delta)
            for e, delta in states(ell, p, restricted=False)
        )
        total += b2 * (log_hi(p) if b2 >= 0 else log_lo(p))
    factor = Fraction(ell**2 + 5 * ell, ell**2 + ell - 12)
    upper = max(Fraction(0), 10 * total * factor / SCALE)
    return ceil_div(upper.numerator, upper.denominator)


def verify_f2(primes: list[int]) -> dict[int, int]:
    """Check f_2(ell) < 2 ell for 401 <= ell < 200000 and return caps in tenths."""
    caps = {}
    # Maintain the four sums of Lemma 2.8 as x = 3 ell increases.
    # Each term that will be subtracted uses a lower bound for its log.
    count = small_count = 0
    harmonic = theta = weighted = small_logs = 0
    for ell in primes:
        if ell >= F2_LIMIT:
            break
        if ell < DIRECT_VOLUME_LIMIT:
            continue
        x = 3 * ell
        while count < len(primes) and primes[count] <= x:
            p = primes[count]
            count += 1
            harmonic += ceil_div(log_hi(p), p - 1)
            theta += log_hi(p)
            weighted += p * log_lo(p)

        # 3 ell is not a square. Thus p < sqrt(x)+1 iff p <= isqrt(x)+1.
        while primes[small_count] <= isqrt(x) + 1:
            small_logs += log_lo(primes[small_count] - 1)
            small_count += 1

        f1_scaled = (
            harmonic
            + ceil_div((x + 1) * theta - weighted, x)
            + small_count * log_hi(x)
            - small_logs
        )
        numerator = (ell**2 + 5 * ell) * (3 * f1_scaled + 10 * log_hi(ell) + 30 * SCALE)
        denominator = 3 * SCALE * (ell**2 + ell - 12)
        assert numerator < 2 * ell * denominator, ("f_2 bound failed", ell)
        caps[ell] = ceil_div(10 * numerator, denominator)
    return caps
