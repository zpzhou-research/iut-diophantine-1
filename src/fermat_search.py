"""Corollary 4.4. Verify the finite search for a + b = c with a <= b.

Write a = x^r, b = y^s and c = z^t. The executable enumerates powers in
dyadic bands of c. Python checks coverage, counts and the exact equalities.
"""

from functools import lru_cache
from math import gcd, isqrt

from .rational_bounds import ln
from .search_workers import run_bands

COUNTERS = ("c_values", "pairs", "parity", "residue1", "residue2", "exact", "primitive")


@lru_cache(maxsize=100_000)
def iroot(n: int, d: int) -> int:
    """Return the floor of the d-th root of a nonnegative integer n."""
    # A strict upper bound follows from n < 2^bit_length(n).
    low = 0
    high = 1 << ((n.bit_length() + d - 1) // d)
    while low + 1 < high:
        mid = (low + high) // 2
        if mid**d <= n:
            low = mid
        else:
            high = mid
    return low


@lru_cache(maxsize=100_000)
def primitive_bases(n: int) -> int:
    """Count integers from 2 to n that are not perfect powers."""
    if n < 2:
        return 0
    # Every integer >= 2 has a unique representation base^d with base
    # not itself a perfect power. Remove exactly those with d >= 2.
    return n - 1 - count_powers(n, 2)


def count_powers(n: int, m: int) -> int:
    """Count distinct powers <= n with maximal exponent at least m."""
    return sum(primitive_bases(iroot(n, d)) for d in range(m, n.bit_length()))


def _largest_c(minimum: int, limit: int) -> int:
    # a >= minimum and b >= c/2 imply minimum * c^2 <= 2abc <= 2 * limit.
    return isqrt(2 * limit // minimum)


def _check_band(record, lower, upper, m, limit):
    """Check the interval, the number of c-values and all surviving witnesses."""
    band = record["band"]
    assert (record["first"], record["last"]) == (lower, upper), band
    expected = count_powers(upper, m) - count_powers(lower - 1, m)
    assert record["c_values"] == expected, band

    # One c can yield many pairs. From the pair count onwards every
    # successive test can only discard candidates.
    counts = [record[key] for key in COUNTERS[1:]]
    assert all(type(value) is int and value >= 0 for value in counts), band
    assert counts == sorted(counts, reverse=True), band
    assert record["exact"] == len(record["witnesses"]), band

    seen = set()
    primitive = 0
    for x, r, y, s, z, t in record["witnesses"]:
        assert min(x, y, z) >= 2 and min(r, s, t) >= m, band
        a, b, c = x**r, y**s, z**t
        assert a <= b and a + b == c, band
        assert lower <= c <= upper and a * b * c <= limit, band
        assert (b, c) not in seen, band
        seen.add((b, c))
        if gcd(b, c) == 1:
            primitive += 1
    assert record["primitive"] == primitive, band


def scan(exe, m, h, jobs, progress=None):
    """Run and verify every band for exponents >= m and product < 2^h."""
    minimum = 2**m
    limit = 2**h - 1
    last = _largest_c(minimum, limit)

    # Band j covers 2^j <= c < 2^(j+1). Since c >= 2 * minimum, start at m+1.
    bands = list(range(m + 1, last.bit_length()))
    records = run_bands(exe, m, h, bands, min(jobs, len(bands)), progress)
    assert [record["band"] for record in records] == bands
    for j, record in zip(bands, records):
        upper = min(last, 2 ** (j + 1) - 1)
        _check_band(record, 2**j, upper, m, limit)
    return records


def small_control(exe):
    """Compare the executable with direct enumeration at m = 2 and h = 18."""
    m, h = 2, 18
    minimum = 2**m
    limit = 2**h - 1
    last = _largest_c(minimum, limit)
    powers = set()
    for base in range(2, isqrt(last) + 1):
        value = base**m
        while value <= last:
            powers.add(value)
            value *= base

    # Count candidate pairs before filtering, then test every difference.
    pairs = 0
    hits = set()
    for c in powers:
        for b in powers:
            a = c - b
            if minimum <= a <= b and a * b * c <= limit:
                pairs += 1
                if a in powers and gcd(b, c) == 1:
                    hits.add((a, b, c))

    records = scan(exe, m, h, jobs=1)
    found = {
        (x**r, y**s, z**t)
        for record in records
        for x, r, y, s, z, t in record["witnesses"]
        if gcd(y, z) == 1
    }
    assert (9, 16, 25) in found and found == hits
    assert sum(record["primitive"] for record in records) == len(hits)
    assert sum(record["pairs"] for record in records) == pairs
    return {
        "min_exponent": m,
        "height_bits": h,
        "pairs": pairs,
        "primitive": sorted(map(list, hits)),
    }


def verify(exe, jobs, progress=None):
    """Check Corollary 4.4 and return the JSON summary and per-band records."""
    m, h = 9, 527
    assert 364 < h * ln(2)[0]  # Theorem 4.2 gives abc < exp(364) < 2^h.
    control = small_control(exe)
    records = scan(exe, m, h, jobs, progress)

    totals = {name: sum(record[name] for record in records) for name in COUNTERS}
    if totals["primitive"]:
        bands = [record["band"] for record in records if record["primitive"]]
        raise ValueError(f"Primitive triple in band(s) {bands}")

    witnesses = [
        {
            "band": record["band"],
            "x": x,
            "r": r,
            "y": y,
            "s": s,
            "z": z,
            "t": t,
            "gcd_BC": gcd(y**s, z**t),
        }
        for record in records
        for x, r, y, s, z, t in record["witnesses"]
    ]
    summary = {
        "min_exponent": m,
        "height_bits": h,
        "product_max": 2**h - 1,
        "bands": len(records),
        "counts": totals,
        "exact_witnesses": witnesses,
        "small_control": control,
    }
    return summary, records
