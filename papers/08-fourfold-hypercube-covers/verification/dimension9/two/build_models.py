"""Build the seven-dimensional sections for the nine-dimensional two-even proof."""

import argparse
from collections import Counter
from functools import reduce
from itertools import permutations
from operator import xor
from pathlib import Path


def parity(bits):
    return bits.bit_count() % 2


def span(vectors):
    values = [0]
    for vector in vectors:
        values.extend(old ^ vector for old in values[:])
    return values


def basis(vectors):
    pivots = {}
    selected = []
    for vector in vectors:
        value = vector
        while value and value.bit_length() in pivots:
            value ^= pivots[value.bit_length()]
        if value:
            pivots[value.bit_length()] = value
            selected.append(vector)
    return selected


def evaluations(functional, vectors):
    return sum(parity(functional & vector) << i for i, vector in enumerate(vectors))


def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in compositions(total - first, parts - 1):
            yield (first,) + rest


def code_models():
    linear_maps = [span(triple) for triple in permutations(range(1, 8), 3)
                   if len(basis(triple)) == 3]
    seen = set()
    for sizes in compositions(12, 7):
        if sizes in seen:
            continue
        stabilizer = []
        for action in linear_maps:
            image = tuple(sizes[i - 1] for i in action[1:])
            seen.add(image)
            if image == sizes:
                stabilizer.append(action)
        columns = [i for i, size in enumerate(sizes, 1) for _ in range(size)]
        present = [i for i, size in enumerate(sizes, 1) if size]
        if len(basis(present)) != 3:
            continue
        words = (word for word in range(4096)
                 if reduce(xor, (c for i, c in enumerate(columns) if word >> i & 1), 0) == 0)
        code_basis = basis(words)
        good = [evaluations(1 << i, code_basis) for i in range(12)]
        if not all(good):
            continue
        assert len(code_basis) == 9
        weight_parity = reduce(xor, good, 0)
        if weight_parity == 0:
            continue
        seen_forms = set()
        for choice in range(1 << len(present)):
            def restricted_form(action):
                mask = sum((choice >> present.index(action[c]) & 1) << i
                           for i, c in enumerate(columns))
                return evaluations(mask, code_basis)

            first = restricted_form(range(8))
            second = first ^ weight_parity
            if not first or not second or first in seen_forms:
                continue
            for action in stabilizer:
                image = restricted_form(action)
                seen_forms.update((image, image ^ weight_parity))
            yield good, first, second


def project(good, first, second):
    weight_parity = first ^ second
    if weight_parity in good:
        return
    common = basis(x for x in range(1, 512)
                   if not parity(x & first) and not parity(x & weight_parity))
    transverse = [next(x for x in range(1, 512)
                       if parity(x & weight_parity) and not parity(x & form))
                  for form in (first, second)]
    coordinates = common + transverse
    assert len(common) == 7 and len(basis(coordinates)) == 9

    def pairing(x, y):
        left = sum(parity(x & form) << i for i, form in enumerate(good))
        right = sum(parity(y & form) << i for i, form in enumerate(good))
        return parity(left & right) ^ (parity(x & weight_parity) * parity(y & weight_parity))

    def matrix_row(x, vectors):
        return sum(pairing(x, y) << i for i, y in enumerate(vectors))

    section = [matrix_row(x, common) for x in common]
    lifts = [matrix_row(x, common) for x in transverse]
    sizes = []
    for x in transverse:
        hyperplane = common + [x]
        sizes.append(2 + len(basis(matrix_row(y, hyperplane) for y in hyperplane)))
    common_size = sum(sizes) // 2 - 1
    # Each eight-dimensional restriction has rank at least 12 - 2*4 = 4.
    assert min(sizes) >= 6
    if not (abs(sizes[0] - sizes[1]) <= 2 and 5 <= common_size <= 8
            and len(basis(section)) == common_size - 2 + common_size % 2):
        return

    forms = [evaluations(form, coordinates) for form in good + [first, second]]
    assert forms[-2:] == [256, 128]
    forced_hits = [[] for _ in forms]
    for point in range(1, 512):
        eligible = [i for i, form in enumerate(forms[:12]) if parity(point & form)]
        assert len(eligible) >= 2
        if len(eligible) > 4:
            continue
        if len(eligible) < 4:
            eligible += [i for i in (12, 13) if not parity(point & forms[i])]
        assert len(eligible) == 4
        for i in eligible:
            forced_hits[i].append(point)
    return common_size, sizes, section, lifts, forms, forced_hits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    initial = list(code_models())
    accepted = [model for raw in initial if (model := project(*raw)) is not None]
    counts = Counter(model[0] for model in accepted)
    assert len(initial) == 180 and counts == {6: 5, 7: 25, 8: 58}
    print(f"{len(initial)} code models, {len(accepted)} sections, by size {sorted(counts.items())}")

    with args.dest.open("w", encoding="ascii") as output:
        print(len(accepted), file=output)
        for common_size, sizes, section, lifts, forms, forced_hits in accepted:
            print(common_size, *sizes, *section, *lifts, file=output)
            print(*forms, file=output)
            for hits in forced_hits:
                print(len(hits), *hits, file=output)


if __name__ == "__main__":
    main()
