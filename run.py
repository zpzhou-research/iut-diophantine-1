"""Recompute the finite checks in paper I and compare them with results/."""

import argparse
import csv
import io
import json
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

from src import fermat_search, height_bounds, interval_bounds, local_volumes
from src.search_progress import clock

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
TASKS = ("local_volumes", "prime_sums", "abc_cover", "heights", "fermat_search")


def verify(task, jobs=None, verbose=True, progress=None):
    """Check all outputs for one task and return its freshly computed JSON data."""
    if jobs is None:
        jobs = default_jobs()
    if jobs < 1:
        raise ValueError("jobs must be positive")

    outputs = {}
    if task == "local_volumes":
        result = local_volumes.table()
    elif task == "prime_sums":
        result = prime_sum_check()
    elif task == "abc_cover":
        result = interval_bounds.verify(progress)
    elif task == "heights":
        result = height_bounds.verify()
    elif task == "fermat_search":
        if verbose:
            print("Fermat search. Allow several minutes. Set the worker count with --jobs.",
                  flush=True)
        with TemporaryDirectory() as tmp:
            exe = compile_cpp("fermat_search.cpp", tmp, ("-lgmpxx", "-lgmp"))
            start = monotonic()
            result, records = fermat_search.verify(exe, jobs, progress)
        outputs["bands.tsv"] = band_table(records)
    else:
        raise ValueError(f"unknown task {task}")

    outputs[f"{task}.json"] = json.dumps(result, indent=2) + "\n"
    for name, actual in outputs.items():
        compare(name, actual)
    if task == "fermat_search" and progress:
        elapsed = clock(monotonic() - start)
        message = f"Fermat | 100% | all {result['bands']} bands verified in {elapsed}"
        progress(message, final=True)
    if verbose:
        for name in outputs:
            print(f"PASS  results/{name}", flush=True)
    if verbose and task == "fermat_search":
        counts = result["counts"]
        print(
            f"{counts['pairs']:,} pairs, {counts['exact']} exact powers after "
            f"filtering, {counts['primitive']} primitive triples.",
            flush=True,
        )
    return result


def compare(filename: str, actual: str) -> None:
    """Locate the first discrepancy without overwriting the reference file."""
    expected = (RESULTS / filename).read_text(encoding="utf-8")
    if actual != expected:
        line = 1
        for a, b in zip(actual, expected):
            if a != b:
                break
            if a == "\n":
                line += 1
        raise ValueError(
            f"fresh computation differs from results/{filename} at line {line}"
        )


def compile_cpp(filename, directory, libraries=()):
    """Build one executable in a temporary directory, honoring CXX."""
    executable = Path(directory) / ("verify.exe" if os.name == "nt" else "verify")
    compiler = os.environ.get("CXX", "g++")
    source = ROOT / "src" / filename
    command = [
        compiler,
        "-O3",
        "-std=c++17",
        str(source),
        *libraries,
        "-o",
        str(executable),
    ]
    subprocess.run(command, check=True)
    return executable


def prime_sum_check() -> dict:
    """Verify the range and sign of the minimum gap in Lemma 2.8."""
    with TemporaryDirectory() as tmp:
        executable = compile_cpp("prime_sums.cpp", tmp)
        result = json.loads(subprocess.check_output([str(executable)], text=True))
    assert (result["first"], result["last"]) == (600_000, 10_000_000)
    assert result["integers"] == 9_400_001 and result["gap_lower_numerator"] > 0
    return result


def band_table(records) -> str:
    """Serialize the per-band counts in the order of the search filters."""
    out = io.StringIO()
    columns = ("band", "first", "last", *fermat_search.COUNTERS)
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(columns)
    writer.writerows([record[key] for key in columns] for record in records)
    return out.getvalue()


def default_jobs() -> int:
    """Use the available logical CPUs up to a maximum of 24 workers."""
    if hasattr(os, "process_cpu_count"):
        available = os.process_cpu_count()
    elif hasattr(os, "sched_getaffinity"):
        try:
            available = len(os.sched_getaffinity(0))
        except OSError:
            available = os.cpu_count()
    else:
        available = os.cpu_count()
    return min(24, available or 1)


def notebook_progress():
    """Update one Jupyter output. The command line needs no IPython installation."""
    from html import escape
    import re
    from IPython.display import DisplayHandle

    status = DisplayHandle()
    status.display({"text/plain": "Preparing the search..."}, raw=True)

    def report(message, final=False):
        # Keep the same readable text in notebook viewers without HTML support.
        data = {"text/plain": message}
        percent = re.search(r"(\d+(?:\.\d+)?)%", message)
        if percent and not final:
            data["text/html"] = (
                f'<progress max="100" value="{percent[1]}" aria-label="Estimated progress" '
                f'style="width:24em;max-width:100%"></progress><br>{escape(message)}'
            )
        status.update(data, raw=True)

    return report


def terminal_progress():
    """Refresh one terminal line. Keep occasional updates in redirected logs."""
    last_log = None

    def report(message, final=False):
        nonlocal last_log
        if sys.stderr.isatty():
            end = "\n" if final else ""
            print(f"\r{message:<76}", end=end, file=sys.stderr, flush=True)
        elif final or last_log is None or monotonic() - last_log >= 15:
            print(message, file=sys.stderr, flush=True)
            last_log = monotonic()

    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", nargs="?", choices=("all", *TASKS), default="all")
    parser.add_argument(
        "--jobs",
        type=int,
        help="Fermat workers (default: available logical CPUs, up to 24)",
    )
    args = parser.parse_args()
    if args.jobs is not None and args.jobs < 1:
        parser.error("--jobs must be positive")
    for task in TASKS if args.task == "all" else (args.task,):
        verify(task, args.jobs, progress=terminal_progress())


if __name__ == "__main__":
    main()
