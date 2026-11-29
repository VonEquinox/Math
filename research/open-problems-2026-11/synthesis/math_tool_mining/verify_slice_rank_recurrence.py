#!/usr/bin/env python3
"""Exact Cartesian shadow weights vs a necessary slice/kernel lower bound.

No search over geometric realizations. A GAP identifies a limitation of the
slice inequality, not a deformation counterexample. Standard library only.
"""

from bisect import bisect_right
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import prod


@cache
def shadow_masks(shape, e):
    vertices = list(product(*(range(n) for n in shape)))
    index = {v: i for i, v in enumerate(vertices)}
    out = []
    for a in vertices:
        if sum(bool(i) for i in a) <= e:
            extension = product(*((i,) if i else range(n) for i, n in zip(a, shape)))
            out.append(sum(1 << index[v] for v in extension))
    return tuple(sorted(out, key=int.bit_count))


@cache
def cartesian(shape, e, kmax):
    n, m = prod(shape), len(shape)
    if e < 0:
        return (0,)
    if e == 0:
        return (0, n)
    if e >= m:
        return tuple(range(min(kmax, n) + 1))
    masks = shadow_masks(shape, e)
    result = [0]
    for k in range(1, min(kmax, len(masks)) + 1):
        best = n
        for fs in combinations(masks, k):
            union = 0
            for mask in fs:
                union |= mask
            size = union.bit_count()
            if size < best:
                best = size
        result.append(best)
    return tuple(result)


def slice_lower(shape, e, k):
    """Use exact *Cartesian* lower-shape H/L inputs to audit the recurrence."""
    candidates = []
    for i, a in enumerate(shape):
        if i and a == shape[i-1]:
            continue
        rest = shape[:i] + shape[i+1:]
        hi = cartesian(rest, e, k)
        lo = cartesian(rest, e-1, k)
        levels = sorted(set(hi + lo))
        h = [bisect_right(hi, x)-1 for x in levels]
        l = [bisect_right(lo, x)-1 for x in levels]
        best, witness = prod(shape)+1, None
        for ts in combinations_with_replacement(range(len(levels)), a):
            cost = sum(levels[t] for t in ts)
            if cost >= best:
                continue
            capacity = sum(l[t] for t in ts) + min(h[t]-l[t] for t in ts)
            if capacity >= k:
                best, witness = cost, tuple(levels[t] for t in ts)
        assert witness is not None
        candidates.append((best, a, witness))
    return max(candidates)


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--kmax", type=int, default=6)
    ap.add_argument("--all", action="store_true", help="also print matching cases")
    args = ap.parse_args()
    shapes = [
        (2,2,2), (2,2,3), (2,3,3), (3,3,3), (2,2,2,2),
        (2,2,2,3), (2,2,3,3), (2,3,3,3), (3,3,3,3),
        (2,2,3,4), (2,3,3,4), (2,3,4,4), (3,3,3,4),
        (2,2,2,2,2), (2,2,2,2,3), (2,2,2,3,3), (2,2,3,3,3),
    ]
    total = gaps = 0
    print("shape\te\tj\tstatus\tslice_bound\tCartesian_weight\tstrongest_cut\tadmitted_slice_sizes")
    for shape in shapes:
        for e in range(1, len(shape)-1):
            counts = cartesian(shape, e, args.kmax)
            for k, exact in enumerate(counts):
                if not k:
                    continue
                bound, a, witness = slice_lower(shape, e, k)
                assert bound <= exact, (shape, e, k, bound, exact)
                total += 1
                gaps += (bound < exact)
                if args.all or bound < exact:
                    print(f"{shape}\t{e}\t{k}\t{'GAP' if bound < exact else 'MATCH'}"
                          f"\t{bound}\t{exact}\t{a}\t{witness}")
    print(f"TOTAL\t{total}\tGAPS\t{gaps}")


if __name__ == "__main__":
    main()

