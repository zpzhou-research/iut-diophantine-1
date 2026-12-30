"""Integer enclosures shared by the two finite ranges of Theorem 3.2.

Use scale 10^10 for logarithms and 10^6 for the two endpoint bounds.
For Y(x) = (slope*x + intercept)/denominator, keep all three integers
until the final square root. No floating-point arithmetic is needed.
"""

from collections.abc import Iterator
from functools import cache
from math import isqrt

SCALE = 10**10
RATIO_SCALE = 10**6
LOG_ERROR = 15
SQRT3_LO = 1_732_050  # millionths
assert SQRT3_LO**2 < 3 * RATIO_SCALE**2


def ceil_div(a: int, b: int) -> int:
    """Return the ceiling of a/b for b > 0."""
    return -(-a // b)


def reduced_log_lower(a: int, b: int) -> int:
    """Return a lower bound for SCALE * log(a/b), with error below 15."""
    assert 0 < b <= a <= 2 * b
    # With u = (a-b)/(a+b) <= 1/3, expand 2 atanh(u). The 14 floors
    # lose less than 14 units in total. The tail beginning at u^29
    # is bounded by (9/4) * SCALE / 3^29 < 1 in these same units.
    p, q = a - b, a + b
    return sum(2 * SCALE * p**j // (j * q**j) for j in range(1, 29, 2))


LOG2_LO = reduced_log_lower(2, 1)
LOG2_HI = LOG2_LO + LOG_ERROR


@cache
def log_bounds(x: int) -> tuple[int, int]:
    """Enclose SCALE * log(x) by removing a power of two."""
    assert x > 0
    m = x.bit_length() - 1
    lower = m * LOG2_LO + reduced_log_lower(x, 1 << m)
    return lower, lower + LOG_ERROR * (m + 1)


def log_lo(x: int) -> int:
    return log_bounds(x)[0]


def log_hi(x: int) -> int:
    return log_bounds(x)[1]


def primes_up_to(limit: int) -> Iterator[int]:
    """Enumerate all primes up to and including limit by Eratosthenes."""
    sieve = bytearray([1]) * (limit + 1)
    sieve[:2] = bytes(2)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p * p :: p] = bytes((limit - p * p) // p + 1)
    p = 1
    while (p := sieve.find(1, p + 1)) >= 0:
        yield p


def error_bound(ratio: int, x: int) -> int:
    """Bound (q1 - sqrt(3))_+ * sqrt(log x) in millionths."""
    excess = max(0, ratio - SQRT3_LO)
    return isqrt(excess**2 * log_hi(x) // SCALE) + 1


def endpoint(num: int, den: int, x: int) -> list[int]:
    """Check both strict inequalities at x with Y(x) = num/den."""
    assert num >= 0 and den > 0 and x > 1
    # q1 = Y(x) / sqrt(x log x). Rounding log x down bounds q1 above.
    # For q2 the logarithm is in the numerator, so use its upper bound.
    square = RATIO_SCALE**2 * num**2 * SCALE // (den**2 * x * log_lo(x))
    q1 = isqrt(square) + 1
    q2 = error_bound(q1, x)
    assert q1 < 6 * RATIO_SCALE and q2 < 12 * RATIO_SCALE, (x, q1, q2)
    return [q1, q2]


def check_endpoints(
    left: int, right: int, *, slope: int, intercept: int, denominator: int
) -> list[list[int]]:
    """Use concavity to certify an affine upper bound on the whole interval."""
    return [endpoint(slope * x + intercept, denominator, x) for x in (left, right)]
