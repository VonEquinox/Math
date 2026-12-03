#!/usr/bin/env python3
"""Verify the upper-bound certificates with integer arithmetic."""

import argparse
import json
from itertools import product
from pathlib import Path


SIX_DIMENSIONAL_EXCESS = {
    1: 3, 2: 2, 3: 1, 4: 2, 5: 1, 6: 1, 8: 1, 10: 1,
    11: 1, 13: 1, 15: 1, 22: 1, 31: 1,
}


def expected_size(dimension, k):
    if dimension == 6:
        return (49 * k + 19) // 20 + SIX_DIMENSIONAL_EXCESS.get(k, 0)
    return 20


def check_cover(planes, dimension, k):
    size = expected_size(dimension, k)
    count = 0
    for normal, rhs, copies in planes:
        if (len(normal) != dimension or not all(type(a) is int for a in normal)
                or not any(normal) or type(rhs) is not int or rhs == 0
                or type(copies) is not int or copies < 1):
            raise ValueError(f"Invalid plane at n={dimension}, k={k}")
        count += copies
    if count != size:
        raise ValueError(f"Expected {size} planes at n={dimension}, k={k}, got {count}")

    for vertex in product(range(2), repeat=dimension):
        hits = sum(copies for normal, rhs, copies in planes
                   if sum(a * x for a, x in zip(normal, vertex)) == rhs)
        need = k if any(vertex) else 0
        exact = need == 0 or (dimension == 6 and k == 20)
        if hits < need or (exact and hits != need):
            raise ValueError(f"Incorrect coverage at n={dimension}, k={k}, x={vertex}: {hits}")


def verify(data):
    if set(data) != {"6", "7"}:
        raise ValueError("Expected certificates for dimensions six and seven")
    six = data["6"]
    if set(six) != {str(k) for k in range(1, 52)} or set(data["7"]) != {"7"}:
        raise ValueError("The finite parameter list differs from the article")

    verified = {}
    for k in range(1, 52):
        entry = six[str(k)]
        if "sum" in entry:
            left, right = entry["sum"]
            if left not in verified or right not in verified or left + right != k:
                raise ValueError(f"Invalid pair of earlier covers at k={k}")
            planes = verified[left] + verified[right]
        else:
            planes = entry["planes"]
        check_cover(planes, 6, k)
        verified[k] = planes

    check_cover(data["7"]["7"]["planes"], 7, 7)
    return verified


def export_unit_weight(planes, k, target):
    encoded = {}
    for normal, rhs, copies in planes:
        if rhs != 1:
            raise ValueError(f"Replay {k} expects normalization to right-hand side 1")
        digits = [1 - a for a in normal]
        digits.append(5 - sum(digits))
        if not all(0 <= digit <= 5 for digit in digits):
            raise ValueError(f"Invalid unit-weight encoding at k={k}")
        label = "".join(map(str, digits))
        encoded[label] = encoded.get(label, 0) + copies
    destination = target / f"upper-{k}-{sum(encoded.values())}-weight1.json"
    with destination.open("x", encoding="utf-8") as output:
        output.write(json.dumps(encoded, sort_keys=True) + "\n")


def export_replay8(verified, target):
    # The control expects nineteen planes and a simple cut graph.
    noncut = next((normal, rhs, 1) for normal, rhs, _ in verified[7]
                  if sorted([*normal, 2 - sum(normal)]) != [0] * 5 + [1, 1])
    export_unit_weight([*verified[7], noncut], 7, target)
    for k in (8, 10):
        export_unit_weight(verified[k], k, target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay56-inputs", type=Path, metavar="DIRECTORY",
                        help="export the two checked upper witnesses to an existing directory")
    parser.add_argument("--replay8-inputs", type=Path, metavar="DIRECTORY",
                        help="export the three positive controls for the eightfold replay")
    args = parser.parse_args()
    path = Path(__file__).with_name("constructions.json")
    verified = verify(json.loads(path.read_text(encoding="utf-8")))
    if args.replay56_inputs is not None:
        for k in (5, 6):
            export_unit_weight(verified[k], k, args.replay56_inputs)
    if args.replay8_inputs is not None:
        export_replay8(verified, args.replay8_inputs)
    print("PASS: all 51 six-dimensional upper bounds and the 20-plane seven-dimensional cover")
    print("PASS: the six-dimensional 49-plane block hits every nonzero vertex exactly 20 times")


if __name__ == "__main__":
    main()
