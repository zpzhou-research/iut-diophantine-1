"""Theorem 3.2. Apply Lemma 3.1 on each interval and check both endpoints."""

from .averaged_intervals import build_prime_sums, prime_slice
from .interval_math import (
    LOG2_HI, RATIO_SCALE, SCALE, ceil_div, check_endpoints, error_bound, log_hi, log_lo,
)
from .local_intervals import AUXILIARY, LOCAL, local_bounds

FIRST_HEIGHT = 180
SWITCH_HEIGHT = 1000
LARGE_HEIGHT = 3 * 10**13


def check_row(left, right, first, second, last, n, a_scaled, c_scaled, d=0):
    """A and C are already rounded up. Use the same bounds at both endpoints."""
    assert 17 <= first < second <= last and n >= 3
    assert 2 * first * second * log_lo(first) > right * SCALE + LOG2_HI
    assert a_scaled >= 0 and c_scaled >= 0
    checks = check_endpoints(
        left, right,
        slope=a_scaled + 4 * SCALE,
        intercept=(
            3 * c_scaled + 6 * (n + 2) * log_hi(last) + 12 * (n - 2) * LOG2_HI
        ),
        denominator=(3 * n - 2) * SCALE + a_scaled,
    )
    return {
        "L": left, "U": right,
        "first": first, "second": second, "last": last, "n": n,
        "d": d, "A_upper_scaled": a_scaled, "C_upper_scaled": c_scaled,
        "endpoints": checks,
    }


def verify(progress=None) -> dict:
    """Recompute both parts of the cover, including shared endpoints twice."""
    if not __debug__:
        raise RuntimeError("Run without -O so all mathematical checks are enabled.")
    check_small_height_constants()
    if progress:
        progress("ABC | combining local bounds on [180, 1000]")
    local_rows = []
    for left, right, d in LOCAL:
        a, c = local_bounds(d)
        local_rows.append(check_row(
            left, right, AUXILIARY[0], AUXILIARY[1], AUXILIARY[-1], len(AUXILIARY),
            a, c, d,
        ))
    local = summarize(local_rows, FIRST_HEIGHT, SWITCH_HEIGHT, 2, (5_930_000, 11_030_000))

    if progress:
        progress("ABC | building prime sums for the remaining intervals")
    primes, alpha, volume = build_prime_sums()
    average_rows = []
    left = SWITCH_HEIGHT
    while left < LARGE_HEIGHT:
        right = min(ceil_div(6 * left, 5), LARGE_HEIGHT)
        i, j = prime_slice(primes, left)
        # Here A is the sum of the alpha's and C is three times the volume sum.
        a = alpha[j] - alpha[i]
        c = 3 * (volume[j] - volume[i]) * (SCALE // 10)
        average_rows.append(check_row(
            left, right, primes[i], primes[i + 1], primes[j - 1], j - i, a, c,
        ))
        left = right
    averaged = summarize(
        average_rows, SWITCH_HEIGHT, LARGE_HEIGHT, 133, (5_940_000, 11_450_000)
    )
    if progress:
        progress("ABC | 135 intervals, 540 endpoint inequalities checked", final=True)
    return {
        "domain": [FIRST_HEIGHT, LARGE_HEIGHT],
        "scale": SCALE,
        "endpoint_scale": RATIO_SCALE,
        "local": local,
        "averaged": averaged,
    }


def check_small_height_constants() -> None:
    """H < 36 log H by concavity on [1.09, 180]. There the first bound suffices."""
    assert 100 * log_lo(3) > 109 * SCALE
    assert 109 * SCALE < 3600 * (log_lo(109) - log_hi(100))
    assert FIRST_HEIGHT * SCALE < 36 * log_lo(FIRST_HEIGHT)
    assert error_bound(6 * RATIO_SCALE, FIRST_HEIGHT) < 12 * RATIO_SCALE


def summarize(
    rows: list[dict], first: int, last: int, count: int, limits: tuple[int, int]
) -> dict:
    """Check interval coverage and retain both bounds at each shared endpoint."""
    assert len(rows) == count
    next_left = first
    for row in rows:
        assert next_left == row["L"] < row["U"], (next_left, row)
        assert len(row["endpoints"]) == 2
        next_left = row["U"]
    assert next_left == last

    pairs = [pair for row in rows for pair in row["endpoints"]]
    maxima = [max(pair[i] for pair in pairs) for i in (0, 1)]
    assert all(value < limit for value, limit in zip(maxima, limits)), maxima
    return {
        "intervals": count,
        "endpoint_pairs": len(pairs),
        "maxima": maxima,
        "rows": rows,
    }
