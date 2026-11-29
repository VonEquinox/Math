#!/usr/bin/env python3
"""Reconstruct all layouts and find an integer obstruction in each alignment.

The only input is the 364 generic templates, independently replayable with
replay_m9_d4_circle_geometry.py. No fitted factor, sampled parameter, stored
private cycle, large search output, or floating-point arithmetic is used.
"""
from collections import Counter, defaultdict
from itertools import combinations
from math import gcd
from pathlib import Path

K = 22
AXES = [(64, 1), (16, 1), (24, 0), (12, 0), (6, 0)]
A = [2,4,8,10,14,16,20,22,26,28,32,32,36,38,42,44,48,50,54,56,60,62]
B = [[0]*11 + [1]*11, [-1,0,-1,0,-1,0,-1,0,-1,0,-1,1,0,1,0,1,0,1,0,1,0,1]]


def nonnegative(a, b):
    """Exact sign certificate for a*q+b throughout q>=1."""
    return a >= 0 and a + b >= 0


def folded(a, b):
    for u, v in AXES:
        a, b = a-u, b-v
        if not nonnegative(a, b):
            assert nonnegative(-a, -b)
            a, b = -a, -b
    return a, b


def physical_grids():
    for bank, constants in enumerate(B):
        assert len(A) == len(constants) == K
        for i, (a, b) in enumerate(zip(A, constants)):
            assert nonnegative(a, b) and nonnegative(64-a, -b)
            if i:
                assert nonnegative(a-A[i-1], b-constants[i-1]-1)
            assert folded(2*a, 2*b+bank) == (2, bank)
        assert folded(0, bank) == (6, -bank)
        exponents = [a-64*b for a,b in zip(A, constants)]
        yield [[exponents[(shift+sign*i) % K] for i in range(K)]
               for shift in range(K) for sign in (-1, 1)]


def private_cycles(rows, cols):
    """Find genuine four-cell circuits with six distinct conic labels."""
    by_colour = defaultdict(dict)
    for i, r in enumerate(rows):
        if r < 0:  # no side retained in this gap
            continue
        for j, c in enumerate(cols):
            if j in (i, (i+1) % K):
                continue
            mask = r & c
            if mask and mask & (mask-1) == 0:
                by_colour[mask].setdefault(i, set()).add(j)
    cycles = set()
    for incidence in by_colour.values():
        for i, j in combinations(sorted(incidence), 2):
            a, b = (i+1) % K, (j+1) % K
            if len({i,a,j,b}) < 4:
                continue
            for c, d in combinations(sorted(incidence[i] & incidence[j]), 2):
                if len({i,a,j,b,c,d}) == 6:
                    cycles.add((i,a,j,b,c,d))
    return sorted(cycles)


def layouts():
    path = Path(__file__).with_name("m9_d4_shadow22_templates.txt")
    hist, ids = Counter(), set()
    for line in path.read_text().splitlines():
        ident, m, *masks = map(int, line.split())
        assert ident not in ids and m in (22,23,24) and len(masks) == 2*m
        assert all(0 < mask < 512 for mask in masks)
        ids.add(ident)
        hist[m] += 1
        rr, cc = masks[:m], masks[m:]
        assert all((rr[i] & cc[j] == 0) == (j in (i, (i+1) % m))
                   for i in range(m) for j in range(m))
        for R, C in [(rr, cc), (cc[1:]+cc[:1], rr)]:
            for marked in combinations(range(m), K):
                yield ([R[i] if marked[(j+1) % K] == (i+1) % m else -1
                        for j, i in enumerate(marked)], [C[i] for i in marked])
    assert hist == {22: 357, 23: 4, 24: 3}


def obstructed(D, cycle):
    i,a,j,b,c,d = cycle
    s = D[i]+D[a]
    g = gcd(D[j]+D[b]-s, D[c]+D[d]-s)
    if not g:
        return False
    odd_part = g // (g & -g)
    return odd_part < 65


def main():
    grids = tuple(physical_grids())
    count, n_layouts = Counter(), 0
    for rows, cols in layouts():
        n_layouts += 1
        cycles = private_cycles(rows, cols)
        assert cycles, n_layouts
        for bank, variants in enumerate(grids):
            for D in variants:
                assert any(obstructed(D, cycle) for cycle in cycles), (n_layouts, bank, D)
                count[bank] += 1
    assert n_layouts == 2554 and count == {0:112376, 1:112376}
    print(f"PASS: {n_layouts} layouts; {sum(count.values())} all-q private-cycle obstructions")


if __name__ == "__main__":
    main()
