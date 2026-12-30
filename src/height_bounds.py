"""Verify the height bounds in Table 1 using the weights in Table 2.

For each row, Theorem 4.2 first bounds H by T. The weighted sum W then
controls H at all ordinary odd primes. Only 2 and the auxiliary primes
can contribute a positive coefficient to H - W/M.
"""

from collections.abc import Iterator
from fractions import Fraction
from math import floor
from typing import NamedTuple

from .local_volumes import alpha, prime, volume
from .rational_bounds import add, ln, printed, scale


class TableRow(NamedTuple):
    """Parameters of a single exponent range and its strict numerical target."""

    k: int  # Least permitted exponent.
    n: int  # Lower bound for the other two exponents in the cubic rows.
    T: int  # Preliminary height cutoff.
    gamma0: int
    primes: tuple[int, ...]
    weights: tuple[int, ...]
    target: str  # Decimal text keeps the comparison exact.

    def positive_valuations(self, vmax: int) -> Iterator[int]:
        """Include 3 in both cubic rows but omit 4 in the second."""
        if self.k == 3 and vmax >= 3:
            yield 3
        yield from range(self.n, vmax + 1)

    def coefficient(self, p: int, v: int, penalty: Fraction) -> Fraction:
        """Return the coefficient of log(p) in W when v = v_p(abc)."""
        # The radical term is present only if w = v_p(N) is positive.
        w = max(0, v - 4) if p == 2 else v
        retained = sum(
            weight
            for ell, weight in zip(self.primes, self.weights)
            if p != ell and w % ell != 0
        )
        # The cubic correction uses v, including at p = 2.
        correction = (3 if v == 3 else -v) * self.gamma0
        return w * retained - (penalty if w else 0) + correction


# Keep the entries in the order printed in Table 2. The last field is
# a tighter comparison target where the calculation gives extra precision.
# fmt: off
ROWS = [
    TableRow(
        3, 4, 60_000, 219579,
        (83, 89, 97), (359100, 359100, 918853), "8356.399",
    ),
    TableRow(
        3, 5, 15_000, 194506,
        (59, 61, 67, 71), (278445, 279290, 279290, 40997), "3335.226",
    ),
    TableRow(
        4, 4, 10_000, 0,
        (43, 47, 53), (139320, 422689, 139320), "2115",
    ),
    TableRow(
        5, 5, 3500, 0,
        (23, 29, 31), (128605, 137302, 135723), "850",
    ),
    TableRow(
        6, 6, 2500, 0,
        (17, 19, 23, 29, 31), (32248, 74238, 80197, 80331, 21819), "565",
    ),
    TableRow(
        7, 7, 2500, 0,
        (11, 13, 17, 19, 23, 29),
        (39193, 49745, 54622, 54622, 50739, 13482), "445",
    ),
    TableRow(
        8, 8, 2500, 0,
        (11, 13, 17, 19, 23, 29, 31),
        (19865, 28015, 35518, 35518, 35518, 35518, 18405), "390",
    ),
    TableRow(
        9, 9, 1100, 0,
        (11, 13, 17, 19, 23, 29, 31),
        (13175, 19374, 27395, 29662, 34196, 29662, 29662), "363.722",
    ),
]
# fmt: on

TABLE_LIMITS = (8360, 3340, 2115, 850, 565, 445, 390, 364)


def check_parameters(data: TableRow) -> None:
    """Validate the weights and certify the preliminary cutoff using Theorem A."""
    assert len(data.primes) == len(data.weights) == len(set(data.primes))
    assert all(prime(ell) and ell >= 11 for ell in data.primes)
    assert data.gamma0 >= 0 and all(weight > 0 for weight in data.weights)

    # log rad(abc) <= radical_ratio * H in each exponent range.
    if data.k == 3:
        assert data.n in (4, 5) and 13 not in data.primes
        radical_ratio = (Fraction(1, 3) + Fraction(1, data.n)) / 2
    else:
        assert data.n == data.k and data.gamma0 == 0 and data.k >= 4
        radical_ratio = Fraction(1, data.k)

    # Since x/log(x) increases above e, this strict comparison gives H < T.
    assert data.T > 3
    assert (1 - 3 * radical_ratio) ** 2 * data.T > 6**2 * ln(data.T)[1]


def valuation_limit(p: int, T: int) -> int:
    """Certify the largest integer v satisfying 2*v*log(p) < T."""
    low, high = ln(p)
    vmax = floor(Fraction(T, 2) / low)
    assert 2 * vmax * high < T < 2 * (vmax + 1) * low, (p, T)
    return vmax


def maximum_deficit(
    data: TableRow, p: int, penalty: Fraction, M: Fraction
) -> tuple[Fraction, dict]:
    """Find eta_p and record the first valuation attaining it."""
    vmax = valuation_limit(p, data.T)
    eta, witness = Fraction(0), 0  # The coefficient vanishes at v = 0.
    for v in data.positive_valuations(vmax):
        deficit = v - data.coefficient(p, v, penalty) / M
        if deficit > eta:
            eta, witness = deficit, v
    return eta, {"vmax": vmax, "gap": str(eta), "attained_at": witness}


def row(number: int, data: TableRow) -> dict:
    """Reproduce one row of Table 1 and its supporting coefficients."""
    check_parameters(data)
    weighted_primes = tuple(zip(data.primes, data.weights))
    penalty = sum(weight * (3 + alpha(ell)) for ell, weight in weighted_primes)

    # For odd p outside the auxiliary primes the ratio depends only on v.
    # The range at p = 3 contains all possible positive valuations.
    ordinary_vmax = valuation_limit(3, data.T)
    M = min(
        data.coefficient(3, v, penalty) / v
        for v in data.positive_valuations(ordinary_vmax)
    )
    assert M > 0, (number, M)

    # Bound W/M, then add the possible deficits in H - W/M.
    terms = []
    for ell, weight in weighted_primes:
        bounds, _ = volume(ell, restricted=(data.k >= 4))
        terms.append(scale(3 * weight / M, bounds))

    exceptional = {}
    for p in (2, *data.primes):
        eta, record = maximum_deficit(data, p, penalty, M)
        exceptional[str(p)] = record
        terms.append(scale(eta, ln(p)))

    final = add(*terms)
    limit = TABLE_LIMITS[number - 1]
    assert final[1] < Fraction(data.target) <= limit, (number, final, data.target)
    return {
        "row": number,
        "k": data.k,
        "initial_T": data.T,
        "ordinary_vmax": ordinary_vmax,
        "q": str(1 / M),
        "exceptional": exceptional,
        "final_interval": printed(final),
        "proof_target": data.target,
        "table_upper": limit,
    }


def verify() -> list[dict]:
    """Check all eight exponent ranges in their printed order."""
    assert len(ROWS) == len(TABLE_LIMITS)
    return [row(i, data) for i, data in enumerate(ROWS, 1)]
