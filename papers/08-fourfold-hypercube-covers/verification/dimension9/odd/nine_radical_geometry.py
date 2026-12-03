#!/usr/bin/env python3
"""Generate the six physical type geometries for the nine-cube root test."""

from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path
import sys


def span(basis):
    """List all linear combinations, indexed by their binary coefficients."""
    words = [0]
    for vector in basis:
        words.extend(word ^ vector for word in tuple(words))
    return words


def geometry_representatives():
    linear_bases = [
        (a, b, c)
        for a, b, c in permutations(range(1, 8), 3)
        if a ^ b ^ c
    ]
    assert len(linear_bases) == 168
    affine_maps = [
        tuple(point ^ translation for point in span(basis))
        for basis in linear_bases
        for translation in range(8)
    ]
    assert len(set(affine_maps)) == 1344

    representatives = []
    for support_size in (7, 8):
        for support in combinations(range(8), support_size):
            if 0 not in support:
                continue
            for extra in combinations_with_replacement(support, 10 - support_size):
                types = support + extra
                multiplicities = tuple(types.count(point) for point in range(8))
                if any(
                    tuple(multiplicities[i] for i in mapping) < multiplicities
                    for mapping in affine_maps
                    if multiplicities[mapping[0]]
                ):
                    continue
                representatives.append((support, extra))
    assert len(representatives) == 6
    return representatives


def geometry_record(support, extra):
    # One zero-type label is the reference. Six distinct nonzero types
    # anchor interpolation. The remaining three labels parametrize t*ell.
    nonzero = support[1:]
    types = nonzero + extra
    assert len(types) == 9 and len(set(types[:6])) == 6
    root = [
        sum(((label_type >> variable) & 1) << i for i, label_type in enumerate(types))
        for variable in range(3)
    ]
    basis = root + [left & right for left, right in combinations(root, 2)]
    basis += [1 << i for i in range(6, 9)]
    coefficient_index = {word: i for i, word in enumerate(span(basis))}
    assert len(coefficient_index) == 512
    product_table = [coefficient_index[left & right] for left in basis for right in basis]
    return product_table + basis


def main(output):
    lines = []
    for index, (support, extra) in enumerate(geometry_representatives(), start=1):
        multiplicities = tuple((support + extra).count(label_type) for label_type in range(8))
        print(
            f"geometry {index}: type counts {multiplicities}",
            file=sys.stderr,
        )
        record = geometry_record(support, extra)
        assert len(record) == 90
        lines.append(" ".join(map(str, record)))
    result = "\n".join(lines) + "\n"
    if output is None:
        sys.stdout.write(result)
    else:
        Path(output).write_text(result, encoding="ascii")


if __name__ == "__main__":
    if len(sys.argv) > 2:
        raise SystemExit("usage: nine_radical_geometry.py [OUTPUT]")
    main(sys.argv[1] if len(sys.argv) == 2 else None)
