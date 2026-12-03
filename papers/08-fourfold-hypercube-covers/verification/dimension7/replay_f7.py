"""Regenerate all dimension-seven models and check the modular rank exclusions."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
from shutil import copy2
import subprocess
import sys
from tempfile import TemporaryDirectory


def run(*pieces, **kwargs):
    return subprocess.run([str(piece) for piece in pieces], check=True, **kwargs)


def verify_file(job):
    executable, model, options = job
    with model.open() as inputs:
        checked = run(executable, *options, stdin=inputs, capture_output=True, text=True)
    assert not checked.stdout.strip(), (model, checked.stdout)
    if not checked.stderr.strip():
        return (0, 0, 0, 0, 0)
    stats = checked.stderr.strip().splitlines()
    fields = stats[-1].split()
    return (len(stats), *(int(fields[index]) for index in (2, 4, 6, 8)))


def replay(scratch, args):
    source = Path(__file__).resolve().parent
    models = scratch / "astra_clifton4"
    models.mkdir()
    for script in ("seven_parity_model.py", "seven_two_bad_models.py", "seven_two_bad_extensions.py"):
        copy2(source / script, models / script)

    run(sys.executable, source.parent / "universal" / "verify_one_bad.py")
    run(sys.executable, source / "verify_seven_capacity.py", source / "seven_augmented_orbits.tsv")
    if args.independent_census:
        census = scratch / "capacity-census"
        run(args.compiler, "-O3", "-std=c++17", source / "seven_independent_census.cpp", "-o", census)
        run(census)
    for index in range(2):
        run(sys.executable, models / "seven_parity_model.py", index, cwd=scratch)
    run(sys.executable, models / "seven_two_bad_models.py", cwd=scratch)
    seeds = run(
        sys.executable, models / "seven_two_bad_extensions.py", cwd=scratch,
        capture_output=True, text=True,
    )
    assert sum(int(line.split()[-1]) for line in seeds.stdout.splitlines()) == 884

    odd_exe, two_exe = scratch / "odd-search", scratch / "two-even-search"
    for executable, name in ((odd_exe, "seven_parity_search.cpp"), (two_exe, "seven_two_bad_search.cpp")):
        run(args.compiler, "-O3", "-std=c++17", source / name, "-o", executable)
    for modulus in (3, 1009) if args.both else (3,):
        options = ("0", "100000", "independent") if modulus == 1009 else ()
        odd_jobs = [(odd_exe, models / f"n7_parity_{i}.txt", options) for i in range(2)]
        two_jobs = [
            (two_exe, file, options)
            for file in sorted((models / "n7_two_bad_inputs").glob("*.txt"))
        ]
        with ThreadPoolExecutor(args.jobs) as pool:
            odd = list(pool.map(verify_file, odd_jobs))
            two = list(pool.map(verify_file, two_jobs))
        assert odd == [(4, 13762560, 256440, 0, 0), (10, 34406400, 152913, 0, 0)], odd
        total = tuple(map(sum, zip(*two)))
        assert len(two) == 72 and total == (884, 468888723, 3123529, 0, 0), total
        print(f"PASS modulus {modulus}, b=0 {odd}, b=2 {total}.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--both", action="store_true", help="also check rank modulo 1009")
    parser.add_argument("--independent-census", action="store_true", help="regenerate high layer data")
    parser.add_argument("--compiler", default=os.environ.get("CXX", "g++"))
    args = parser.parse_args()
    with TemporaryDirectory(prefix="clifton-f7-") as directory:
        replay(Path(directory), args)
