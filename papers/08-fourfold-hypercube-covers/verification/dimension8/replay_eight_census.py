"""Regenerate and compare all 428,449 noncut dimension-eight trace orbits."""

import argparse
from collections import Counter
from itertools import pairwise
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


EXPECTED = 428449
LAYER_WEIGHTS = (75, 15, 7, 3)


def compile_source(compiler, source, executable):
    subprocess.run([compiler, "-O3", "-std=c++17", source, "-o", executable], check=True)


def verify_capacity_summaries(records):
    large_odd_areas = set()
    large_four_label_areas = set()
    area_caps = {}
    weight_caps = [0, 0]
    threshold_denominators = Counter()
    highest_quarter_weight = 0
    lowest_odd_near_cap = 816

    for record in records:
        denominator, *values = map(int, record.split())
        numerators = tuple(values[:9])
        layers = values[9:]
        area = sum(layers)
        support_size = sum(numerator % 2 for numerator in numerators)
        parity = denominator % 2
        weight = sum(a * b for a, b in zip(LAYER_WEIGHTS, layers, strict=True))
        area_caps[support_size] = max(area_caps.get(support_size, 0), area)
        weight_caps[parity] = max(weight_caps[parity], weight)

        if weight >= (612 if parity else 276):
            threshold_denominators[denominator] += 1
        if denominator == 4:
            highest_quarter_weight = max(highest_quarter_weight, weight)
        if parity and weight >= 756:
            lowest_odd_near_cap = min(lowest_odd_near_cap, weight)

        orbit = (denominator, tuple(numerator for numerator in numerators if numerator), area)
        if parity and area > 70:
            large_odd_areas.add(orbit)
        if support_size == 4 and area > 64:
            large_four_label_areas.add(orbit)

    assert area_caps == {4: 96, 6: 80, 8: 70}
    assert weight_caps == [480, 816]
    assert threshold_denominators == {1: 13, 2: 696, 4: 184}
    assert highest_quarter_weight == 336 and lowest_odd_near_cap == 768
    assert large_odd_areas == {
        (1, (-1, 1, 1, 1), 96),
        (1, (-1, -1, 1, 1, 1, 1), 80),
        (3, (1, 1, 1, 1, 1, 1), 80),
    }
    assert large_four_label_areas == {(1, (-1, 1, 1, 1), 96), (2, (1, 1, 1, 1), 96)}
    print("PASS: the area bounds and all five-even threshold counts agree with the text.")


def replay(directory, compiler):
    source = Path(__file__).resolve().parent
    absolute, signed, independent = (
        directory / name for name in ("absolute", "signed", "independent")
    )
    for name, executable in (
        ("eight_positive_normals.cpp", absolute),
        ("eight_signed_profiles.cpp", signed),
        ("independent_census.cpp", independent),
    ):
        compile_source(compiler, source / name, executable)

    magnitudes = directory / "magnitudes.txt"
    first, second = directory / "primary.tsv", directory / "independent.tsv"
    subprocess.run([absolute, magnitudes], check=True)
    assert len(magnitudes.read_bytes().splitlines()) == 3287
    table = source.parent / "dimension7" / "seven_augmented_orbits.tsv"
    with (directory / "layer-profile-multiplicities.txt").open("w") as log:
        subprocess.run(
            [signed, magnitudes, table, directory / "high-mass.tsv", first],
            stdout=log, check=True,
        )
    subprocess.run([independent, second], check=True)

    known = sorted(first.read_bytes().splitlines())
    replayed = sorted(second.read_bytes().splitlines())
    assert len(known) == len(replayed) == EXPECTED
    assert all(a != b for a, b in pairwise(known))
    assert all(a != b for a, b in pairwise(replayed))
    for first_row, second_row in zip(known, replayed, strict=True):
        assert first_row == second_row, (first_row, second_row)
    print(f"PASS: all {EXPECTED:,} signed primitive normals and their four layer counts agree.")
    verify_capacity_summaries(known)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", default=os.environ.get("CXX", "g++"))
    parser.add_argument("--output-dir", type=Path, help="Keep both catalogues and their generators in this directory")
    args = parser.parse_args()
    if args.output_dir is not None:
        args.output_dir.mkdir(parents=True, exist_ok=True)
        replay(args.output_dir.resolve(), args.compiler)
    else:
        with TemporaryDirectory(prefix="clifton-f8-census-") as scratch:
            replay(Path(scratch), args.compiler)
