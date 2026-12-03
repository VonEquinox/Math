#!/usr/bin/env python3
"""Verify the complementary rank-seven masks with at most 14 positives."""

import argparse
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from run_rank7verified import forest_counts, shard_jobs, symbolic_counts

ROOT = Path(__file__).resolve().parent


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path, help="completed budget-35 output directory")
    parser.add_argument("out", type=Path, help="new directory for low-positive results")
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    files = {path.stem: path for path in args.source.glob("*.sign")}
    expected = {f"{p}_{q}_{index}" for p, q, index, _ in shard_jobs(35)}
    assert set(files) == expected, "Expected the complete budget-35 shard set."

    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    binaries = [out / "emit_low.bin", out / "forest.bin"]
    compiler = os.environ.get("CXX", "g++")
    for source, binary in zip(("symbolic7.cpp", "explicit7.cpp"), binaries):
        subprocess.run(
            [compiler, "-O3", "-std=c++17", str(ROOT / source), "-o", str(binary)],
            check=True,
        )
    symbolic, forest = binaries

    def check_shard(path):
        p, q, _ = path.stem.split("_")
        high = symbolic_counts(path.with_suffix(".symlog"))
        shape_count, signs, _, complete, high_count = high
        high_forest = forest_counts(path.with_suffix(".signlog"))
        assert high_forest == (high_count, high_count, 0, 0, high_count, 0)

        prefix = out / path.stem
        todo = prefix.with_suffix(".low")
        symbolic_log = prefix.with_suffix(".symlog")
        forest_log = prefix.with_suffix(".explog")
        failures = prefix.with_suffix(".fail")
        with path.open("rb") as source, todo.open("wb") as cases, symbolic_log.open("w") as log:
            subprocess.run(
                [symbolic, p, q, "--low-positive"],
                stdin=source, stdout=cases, stderr=log, check=True,
            )
        with todo.open("rb") as cases, failures.open("wb") as rejected, forest_log.open("w") as log:
            subprocess.run(
                [forest, p, q], stdin=cases, stdout=rejected, stderr=log, check=True,
            )
        low_shapes, low_signs, _, low_complete, low_count = symbolic_counts(symbolic_log)
        assert (low_shapes, low_signs, low_complete) == (shape_count, signs, complete)
        assert high_count + low_count == complete
        assert forest_counts(forest_log) == (low_count, low_count, 0, 0, low_count, 0)
        assert failures.stat().st_size == 0
        print(path.stem, complete, low_count, low_count, 0, flush=True)
        return complete, low_count, low_count, 0

    inputs = sorted(files.values(), key=lambda path: path.stat().st_size, reverse=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        totals = list(map(sum, zip(*pool.map(check_shard, inputs))))
    assert totals == [23_651, 1_770, 1_770, 0], totals
    print("TOTAL complete low forest unresolved", totals, flush=True)


if __name__ == "__main__":
    main()
