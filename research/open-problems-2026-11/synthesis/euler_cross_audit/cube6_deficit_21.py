"""An exact optimal total-shortage-3 witness with profile (2,1)."""
from collections import Counter
from itertools import combinations, product

planes = [
    tuple(int(k in (i, j)) for k in range(7))
    for i, j in combinations(range(7), 2)
    if (i, j) != (0, 1)
]
planes.extend(
    tuple(0 if k == i else -3 if k == j else 1 for k in range(7))
    for i, j in enumerate((1, 0, 3, 4, 5, 6, 2))
)
planes.remove((0, -3, 1, 1, 1, 1, 1))
planes.remove((1, 1, 0, -3, 1, 1, 1))
planes.extend(((1, 1, 0, -2, 1, 0, 1), (0, 1, 1, 1, 1, -3, 1)))
assert len(planes) == len(set(planes)) == 27
assert all(sum(plane) == 2 for plane in planes)
counts = {}
for v in product((0, 1), repeat=6):
    support = tuple(i+1 for i in range(6) if v[i])
    counts[support] = sum(sum(a*x for a,x in zip(plane, v)) == 1 for plane in planes)
assert counts.pop(()) == 0
assert Counter(counts.values()) == {9:1, 10:1, 11:37, 12:22, 13:2}
assert {s: 11-n for s,n in counts.items() if n < 11} == {(6,):2, (1,):1}
print("PASS: native six coordinates, total shortage 3 with profile (2,1)")
