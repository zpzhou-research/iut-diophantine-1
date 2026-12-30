"""Enclose logarithms and pi by fractions, then round displayed bounds outwards."""

from __future__ import annotations

from decimal import ROUND_HALF_EVEN, Context, Decimal
from fractions import Fraction
from functools import cache
from math import ceil, floor

Interval = tuple[Fraction, Fraction]
ARITH = Context(prec=48, rounding=ROUND_HALF_EVEN)


def outward(x: int | Fraction, function: str, upper: bool) -> Fraction:
    """Enclose an increasing, correctly rounded Decimal function at x."""
    value = Fraction(x)
    step = ARITH.next_plus if upper else ARITH.next_minus

    # Both the conversion of x and the evaluation of the function can round.
    rounded = ARITH.divide(Decimal(value.numerator), Decimal(value.denominator))
    argument = step(rounded)
    result = getattr(ARITH, function)(argument)
    return Fraction(step(result))


@cache
def ln(x: int | Fraction) -> Interval:
    """Return lower and upper bounds on the natural logarithm of x > 0."""
    return outward(x, "ln", False), outward(x, "ln", True)


def scale(c: int | Fraction, interval: Interval) -> Interval:
    """Multiply both endpoints by c, reversing their order if c is negative."""
    low, high = interval
    if c < 0:
        return c * high, c * low
    return c * low, c * high


def add(*intervals: Interval) -> Interval:
    """Add intervals exactly, endpoint by endpoint."""
    low = sum((lower for lower, _ in intervals), Fraction(0))
    high = sum((upper for _, upper in intervals), Fraction(0))
    return low, high


def decimal_bound(x: int | Fraction, digits: int, upper: bool) -> str:
    """Format a single endpoint with directed rounding and no float conversion."""
    unit = 10**digits
    numerator = ceil(x * unit) if upper else floor(x * unit)
    whole, fraction = divmod(abs(numerator), unit)
    sign = "-" if numerator < 0 else ""
    return f"{sign}{whole}.{fraction:0{digits}d}"


def printed(interval: Interval, digits: int = 12) -> list[str]:
    """Format both endpoints for the published JSON tables."""
    low, high = interval
    return [
        decimal_bound(low, digits, upper=False),
        decimal_bound(high, digits, upper=True),
    ]


def arctan_reciprocal(q: int) -> Interval:
    """Bracket arctan(1/q) by consecutive sums of the alternating series."""
    x = Fraction(1, q)
    upper = sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(39))
    lower = upper - x**79 / 79
    return lower, upper


# Machin's formula gives a rational interval for pi before any decimal rounding.
PI = add(scale(16, arctan_reciprocal(5)), scale(-4, arctan_reciprocal(239)))
LOG_PI = ln(PI[0])[0], ln(PI[1])[1]
