"""Estimate the time left in the search for Corollary 4.4.

The reference counts are used only for the display. No counts, times or
estimates from this module go back to the search or to the verifier.
"""

import csv
from heapq import heapreplace
from pathlib import Path
from threading import Lock
from typing import NamedTuple


class Sample(NamedTuple):
    """Cumulative counts and elapsed time for one band."""

    c_values: int
    pairs: int
    seconds: float


def clock(seconds):
    minutes, seconds = divmod(round(seconds), 60)
    return f"{minutes}:{seconds:02d}"


def reference_counts(order):
    """Read only the two columns needed to estimate the work left per band."""
    path = Path(__file__).resolve().parents[1] / "results" / "bands.tsv"
    try:
        with path.open(encoding="utf-8") as stream:
            rows = csv.DictReader(stream, delimiter="\t")
            counts = {int(r["band"]): (int(r["c_values"]), int(r["pairs"])) for r in rows}
        return {band: counts[band] for band in order}
    except (OSError, KeyError, TypeError, ValueError, csv.Error):
        # A missing or damaged table disables the estimate. The final
        # comparison in run.py still requires an exact match.
        return {}


def estimate(expected, first, latest, workers):
    """Estimate the fraction of work done and seconds left, or wait for data."""
    # Use the change since each band's first report to exclude startup time.
    # Bands with no pairs measure the cost of enumerating c alone.
    scan_values = mixed_values = pairs = 0
    scan_time = mixed_time = 0.0
    for band, sample in latest.items():
        start = first[band]
        if expected[band][1] == 0:
            scan_values += sample.c_values - start.c_values
            scan_time += sample.seconds - start.seconds
        else:
            mixed_values += sample.c_values - start.c_values
            pairs += sample.pairs - start.pairs
            mixed_time += sample.seconds - start.seconds
    if not scan_values or not pairs:
        return None

    # Subtract the time spent enumerating c to isolate the pair tests.
    per_value = scan_time / scan_values
    per_pair = (mixed_time - mixed_values * per_value) / pairs
    if per_value <= 0 or per_pair <= 0:
        return None

    # In dispatch order, assign each remaining piece to the first free worker.
    # A long band still belongs to one worker even if all the others finish.
    loads = [0.0] * workers
    total = 0.0
    for band, (values, pairs) in expected.items():
        total += values * per_value + pairs * per_pair
        seen = latest.get(band, Sample(0, 0, 0))
        remaining = max(0, values - seen.c_values) * per_value
        remaining += max(0, pairs - seen.pairs) * per_pair
        heapreplace(loads, loads[0] + remaining)
    if total <= 0:
        return None
    return 1 - sum(loads) / total, max(loads)


class SearchProgress:
    """Workers report counts. Only the main thread updates the display."""

    def __init__(self, order, workers):
        self.expected = reference_counts(order)
        self.workers = workers
        self.first = {}
        self.latest = {}
        self.lock = Lock()
        self.percent = 0.0

    def record(self, record, seconds):
        # Replace the previous report for this band. Never add it twice.
        band = record["band"]
        sample = Sample(record["c_values"], record["pairs"], seconds)
        with self.lock:
            self.first.setdefault(band, sample)
            self.latest[band] = sample

    def line(self, elapsed):
        with self.lock:
            first, latest = self.first.copy(), self.latest.copy()
        unit = "worker" if self.workers == 1 else "workers"
        prefix = f"Fermat | {self.workers} {unit} | elapsed {clock(elapsed)}"
        if not self.expected:
            return f"{prefix} | {sum(s.pairs for s in latest.values()):,} pairs counted"
        prediction = None
        if elapsed >= 3:
            prediction = estimate(self.expected, first, latest, self.workers)
        if prediction is None:
            return f"{prefix} | measuring speed..."
        fraction, seconds = prediction
        # Small changes in speed should not move the display backwards.
        # Reserve 100% for the final comparisons in run.py.
        self.percent = max(self.percent, min(99.9, 100 * fraction))
        eta = f"~{clock(seconds)} left" if seconds >= 1 else "finishing..."
        return f"{prefix} | est. {self.percent:.1f}% | {eta}"
