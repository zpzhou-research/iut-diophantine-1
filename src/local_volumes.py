"""Compute the two volumes in Proposition 2.7 and Remark 2.7.1.

Corollary 1.13 gives the local coefficients B_0, B_1 and B_2. Only log(p)
and log(pi) require interval bounds. All other calculations are exact.
"""

from fractions import Fraction
from functools import cache
from math import isqrt

from .rational_bounds import LOG_PI, Interval, add, ln, printed, scale


def prime(n: int) -> bool:
    """Test primality by trial division for the small volume tables."""
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def ramification_indices(
    ell: int, p: int, restricted: bool = False
) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """Return the good and multiplicative indices at p, in that order."""
    if p == 2:
        # Remark 2.7.1 changes only the good indices at 2.
        good = (2,) if restricted else (2, 4, 6, 8, 12, 16, 24, 48)
        return good, (2, 6, 2 * ell, 6 * ell)
    if p == 3:
        return (2, 6, 8), (2, 6, 2 * ell, 6 * ell)
    if p == ell:
        t = ell - 1
        good = (t, ell * t, ell**2 - 1)
        multiplicative = (t, ell * t)
        if ell % 3 == 2:
            multiplicative += (3 * t, 3 * ell * t)
        return good, multiplicative
    return (1,), (1, 3, ell, 3 * ell)


def states(ell: int, p: int, restricted: bool) -> list[tuple[int, int]]:
    """List admissible pairs (e, delta), with delta = 1 for multiplicative reduction."""
    good, multiplicative = ramification_indices(ell, p, restricted)
    return [(e, 0) for e in good] + [(e, 1) for e in multiplicative]


def local_parameters(p: int, e: int) -> tuple[int, int, int]:
    """Return e*d_p(e), e*a_p(e), e*b_p(e) as integers (Corollary 1.13)."""
    remaining = e
    valuation = 0
    while remaining % p == 0:
        valuation += 1
        remaining //= p
    d_scaled = e - 1 + e * valuation
    a_scaled = 1 + e // (p - 1)  # ceil((e + 1) / (p - 1))

    # The successive differences e - (p - 1)*p^n of n*e - p^n decrease.
    # Stop at the first n where the next term cannot be larger.
    n, power = 0, 1
    while (p - 1) * power < e:
        n += 1
        power *= p
    b_scaled = n * e - power
    return d_scaled, a_scaled, b_scaled


def local_coefficient(ell: int, p: int, e: int, delta: int) -> Fraction:
    """Compute B_1(p, e, delta) for the fixed base index 3."""
    d_scaled, a_scaled, b_scaled = local_parameters(p, e)
    half = (ell - 1) // 2
    vp_2p = 2 if p == 2 else 1

    # Sum e * B_0(p, e, j) at this fixed e before taking a maximum over e.
    total_scaled = 0
    for j in range(1, half + 1):
        numerator = j * d_scaled + (j + 1) * a_scaled
        ceiling = (numerator + e - 1) // e
        larger = max(ceiling, (j + 1) * vp_2p)
        total_scaled += e * larger + (j + 1) * b_scaled

    mean_term = Fraction(4 * total_scaled, e * (ell + 5) * half)
    ell_zero = ell if e % ell == 0 else 1
    correction = delta * (1 - Fraction(1, 3 * ell_zero))
    return mean_term - correction


def alpha(ell: int) -> Fraction:
    """Return the coefficient alpha_ell in Proposition 2.7."""
    return Fraction(20 * ell + 28, ell**2 + ell - 12)


@cache
def volume(ell: int, restricted: bool) -> tuple[Interval, int]:
    """Enclose Vol(R_ell) and count the admissible pairs tested across primes."""
    if not prime(ell) or ell < 11:
        raise ValueError(f"inadmissible auxiliary prime {ell}")

    terms = [LOG_PI]
    state_count = 0
    # Outside this prime range, Corollary 1.13 gives B_2(p) = 0.
    for p in filter(prime, range(2, 3 * ell + 2)):
        pairs = states(ell, p, restricted)
        b2 = max(local_coefficient(ell, p, e, delta) for e, delta in pairs)
        terms.append(scale(b2, ln(p)))
        state_count += len(pairs)

    factor = Fraction(ell**2 + 5 * ell, ell**2 + ell - 12)
    low, high = scale(factor, add(*terms))
    return (max(Fraction(0), low), max(Fraction(0), high)), state_count


def table() -> list[dict]:
    """Compute both datasets for each auxiliary prime from 11 through 113."""
    rows = []
    for ell in filter(prime, range(11, 114)):
        general, count = volume(ell, restricted=False)
        restricted, restricted_count = volume(ell, restricted=True)
        rows.append(
            {
                "ell": ell,
                "general": printed(general),
                "restricted": printed(restricted),
                "general_states": count,
                "restricted_states": restricted_count,
            }
        )
    return rows
