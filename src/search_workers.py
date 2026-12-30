"""Distribute dyadic bands among persistent C++ search processes.

A worker reads one band index and returns one final record. It may also
report counts before finishing. Only final records enter the verification.
"""

import json
import subprocess
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from contextlib import ExitStack
from time import monotonic

from .search_progress import SearchProgress


def band_cost(j, m, h):
    """Estimate a band's cost for scheduling only."""
    if (m, h) != (9, 527):
        return 1.0

    # Counts of ninth powers in a band grow roughly as 2^(j/9).
    # The final band is partial. Use band 258 as one unit of work.
    powers = 0.5 if j == 259 else 2 ** ((j - 258) / 9)

    # Pair counts initially grow as the square of the number of powers.
    # Near c^3 = 4 * 2^527 the product limit starts shrinking the b-window.
    # Timings put the peak near four units, then about half that cost in
    # band 176 and roughly an eightfold decline per band after that.
    if j <= 175:
        pairs = 4 * 2 ** (2 * (j - 175) / 9)
    else:
        pairs = 2 * 2 ** (-3 * (j - 176))
    return powers + pairs


def read_band(process, band, tracker=None):
    """Keep progress reports separate from the final result of a band."""
    start = monotonic()
    process.stdin.write(f"{band}\n")
    process.stdin.flush()
    for line in process.stdout:
        record = json.loads(line)
        if record["band"] != band:
            raise ValueError(f"unexpected band {record['band']}, expected {band}")
        if tracker is not None:
            tracker.record(record, monotonic() - start)
        if not record.get("progress"):
            return record
    raise RuntimeError(f"search worker stopped in band {band}")


def stop_worker(process):
    """Terminate an unfinished worker if a search fails or is interrupted."""
    if process.poll() is None:
        process.kill()


def _start_worker(stack, exe, m, h, report):
    command = [str(exe), str(m), str(h)]
    if report:
        command.append("--progress")
    process = stack.enter_context(
        subprocess.Popen(
            command,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            text=True,
        )
    )
    stack.callback(stop_worker, process)
    return process


def run_bands(exe, m, h, bands, workers, progress):
    """Keep one request in flight per process and return records in band order."""
    costs = {j: band_cost(j, m, h) for j in bands}
    # Band 250 has many powers but no pairs. Run it alongside the bands
    # with many pairs so that we can measure both costs early.
    order = sorted(bands, key=costs.get, reverse=True)
    if (m, h) == (9, 527) and 250 in order:
        order.remove(250)
        order.insert(0, 250)
    pending = iter(order)
    tracker = SearchProgress(order, workers) if progress and (m, h) == (9, 527) else None
    active = {}
    records = []
    begin = last_update = monotonic()
    if tracker:
        progress(tracker.line(0))

    # Each thread waits on a pipe. On failure, stop the processes before
    # waiting for the threads so that a blocked read can finish.
    with ThreadPoolExecutor(workers) as pool, ExitStack() as stack:
        processes = [
            _start_worker(stack, exe, m, h, report=tracker is not None)
            for _ in range(workers)
        ]

        def assign(process):
            band = next(pending, None)
            if band is not None:
                future = pool.submit(read_band, process, band, tracker)
                active[future] = process

        for process in processes:
            assign(process)

        while active:
            timeout = max(0, last_update + 1 - monotonic()) if tracker else None
            done, _ = wait(active, timeout=timeout, return_when=FIRST_COMPLETED)
            for future in done:
                process = active.pop(future)
                records.append(future.result())
                assign(process)

            now = monotonic()
            if tracker and now - last_update >= 1:
                progress(tracker.line(now - begin))
                last_update = now

        for process in processes:
            process.stdin.close()
            if process.wait():
                status = process.returncode
                raise RuntimeError(f"search worker exited with status {status}")

    if tracker:
        progress("Fermat | checking band coverage, counts and equalities...")
    return sorted(records, key=lambda record: record["band"])
