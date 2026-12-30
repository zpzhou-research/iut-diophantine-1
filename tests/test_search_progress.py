"""Exercise the display without timing a real search."""

import io
import json
import unittest
from types import SimpleNamespace
from unittest.mock import patch

import run
from src.search_progress import Sample, SearchProgress, estimate
from src.search_workers import read_band


class SearchEstimates(unittest.TestCase):
    def test_two_costs_and_worker_count(self):
        # From the first band we infer 0.1 second per c. In the second,
        # ten more c and forty pairs take 3 seconds, hence 0.05 per pair.
        expected = {250: (100, 0), 175: (60, 200)}
        first = {250: Sample(10, 0, 10), 175: Sample(10, 10, 10)}
        latest = {250: Sample(50, 0, 14), 175: Sample(20, 50, 13)}
        fraction, remaining = estimate(expected, first, latest, workers=2)
        self.assertAlmostEqual(fraction, 9.5 / 26)
        self.assertAlmostEqual(remaining, 11.5)
        self.assertAlmostEqual(estimate(expected, first, latest, workers=1)[1], 16.5)

    def test_wait_for_both_rates(self):
        expected = {250: (100, 0), 175: (60, 200)}
        first = {250: Sample(10, 0, 1)}
        latest = {250: Sample(50, 0, 5)}
        self.assertIsNone(estimate(expected, first, latest, workers=2))

    def test_completion_requires_verification(self):
        with patch("src.search_progress.reference_counts", return_value={1: (10, 0), 2: (10, 20)}):
            tracker = SearchProgress([1, 2], 2)
        for band, pairs in [(1, 0), (2, 20)]:
            tracker.record({"band": band, "c_values": 5, "pairs": pairs // 2}, 1)
            tracker.record({"band": band, "c_values": 10, "pairs": pairs}, band + 1)
        self.assertIn("99.9%", tracker.line(5))
        self.assertNotIn("100%", tracker.line(5))

    def test_failed_comparison_never_reports_success(self):
        messages = []
        def report(message, final=False):
            messages.append(message)

        with patch.object(run, "compile_cpp"), \
             patch.object(run.fermat_search, "verify", return_value=({"bands": 250}, [])), \
             patch.object(run, "compare", side_effect=[None, ValueError("mismatch")]):
            with self.assertRaisesRegex(ValueError, "mismatch"):
                run.verify("fermat_search", jobs=2, verbose=False, progress=report)
        self.assertFalse(any("100%" in message for message in messages))


class WorkerMessages(unittest.TestCase):
    def test_only_the_final_record_is_returned(self):
        reports = [{"band": 89, "progress": True, "pairs": 10},
                   {"band": 89, "progress": True, "pairs": 20}]
        final = {"band": 89, "pairs": 30}
        lines = "".join(json.dumps(row) + "\n" for row in reports + [final])
        worker = SimpleNamespace(stdin=io.StringIO(), stdout=io.StringIO(lines))
        self.assertEqual(read_band(worker, 89), final)
        self.assertEqual(worker.stdin.getvalue(), "89\n")

    def test_partial_report_is_not_a_result(self):
        partial = '{"band": 89, "progress": true, "pairs": 20}\n'
        worker = SimpleNamespace(stdin=io.StringIO(), stdout=io.StringIO(partial))
        with self.assertRaises(RuntimeError):
            read_band(worker, 89)
