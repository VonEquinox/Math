"""Check the no-cut argument directly from the regenerated orbit representatives."""

from collections import Counter
from itertools import combinations
from pathlib import Path
from sys import argv


EXPECTED = {
    (1, (-1, 0, 0, 0, 1, 1, 1)): 24,
    (2, (0, 0, 0, 1, 1, 1, 1)): 24,
    (1, (-1, -1, 0, 1, 1, 1, 1)): 20,
    (3, (0, 1, 1, 1, 1, 1, 1)): 20,
    (1, (-2, -1, 1, 1, 1, 1, 1)): 15,
    (1, (-1, -1, -1, 1, 1, 1, 2)): 15,
    (4, (1, 1, 1, 1, 1, 1, 2)): 15,
    (1, (-2, -2, 1, 1, 1, 1, 2)): 12,
}

cuts = [tuple(choice) for size in (1, 2, 3) for choice in combinations(range(7), size)]
seen = set()
qualifying = {}
for line in Path(argv[1]).read_text().splitlines():
    denominator, *coefficients, base_trace = map(int, line.split())
    assert len(coefficients) == 6
    check_trace = sum(
        1 << (x - 1)
        for x in range(1, 64)
        if sum(a for i, a in enumerate(coefficients) if x & (1 << i)) == denominator
    )
    assert check_trace == base_trace
    augmented = tuple(sorted([*coefficients, 2 * denominator - sum(coefficients)]))
    orbit = denominator, augmented
    if orbit in seen:
        continue
    seen.add(orbit)
    incidences = [s for s in cuts if sum(augmented[i] for i in s) == denominator]
    counts = Counter(map(len, incidences))
    area = len(incidences)
    weight = 5 * counts[1] + counts[2] + 3 * counts[3]
    if orbit == (1, (0, 0, 0, 0, 0, 1, 1)):
        assert area == 32
        continue
    assert area <= 24 and weight <= 60
    if area < 12 or weight < 44:
        continue
    walsh = {
        size: [
            sum((-1) ** len(set(t).intersection(s)) for s in incidences)
            for t in combinations(range(7), size)
        ]
        for size in (4, 6)
    }
    if area == 24:
        assert not any(walsh[6]) and sorted(map(abs, walsh[4])) == [0] * 34 + [24]
    if area == 20:
        assert not any(value % 20 for value in walsh[6])
    if area == 15:
        assert max(map(abs, walsh[6])) == 15
    if area == 12:
        assert set(walsh[6]) != {-4}
    qualifying[orbit] = area

assert qualifying == EXPECTED
print(f"PASS dimension 6 Walsh check: {len(seen)} augmented orbits, eight candidate slopes.")
