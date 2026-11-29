"""Exact necessary-support exclusions for 11-term products of xc=6 hexagons.

The math note proves that mixed counts 5 and 6 reduce to the respective
configurations enumerated here. This program checks only support and Hall
constraints, not arbitrary matrix feasibility, and makes no claim about
mixed counts 7 through 11. Requires Python >=3.10.
"""
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product

N = 6
FULL = (1 << N) - 1
V = range(N)


def points(mask):
    return [i for i in V if (mask >> i) & 1]


def mask(indices):
    return sum(1 << i for i in set(indices))


def permute(rows, offset, step):
    return mask((offset + step*i) % N for i in points(rows))


def blocked(rows):
    """Facet i forbids vertices i and i+1."""
    return rows | ((rows << 1) & FULL) | (rows >> (N-1))


def allowed(rows):
    return FULL ^ blocked(rows)


NONZERO = tuple(x for x in range(1, FULL+1) if allowed(x))


@lru_cache(None)
def matching(supports):
    """A perfect matching for the six labels through a 6-bit DP."""
    states = {0}
    for s in supports:
        states = {a | (1 << u) for a in states for u in points(s & ~a)}
        if not states:
            return False
    return FULL in states


def hall(rows):
    return (matching(tuple(sorted(rows, key=int.bit_count)))
         and matching(tuple(sorted(map(allowed, rows), key=int.bit_count))))


def row_degree(rows, cap=3):
    return all(sum((a >> r) & 1 for a in rows) <= cap for r in V)


def row_coverage(r, rows):
    ans = 0
    for a in rows:
        if a >> r & 1:
            ans |= allowed(a)
    return ans


@lru_cache(None)
def slice_ok(rows):
    if any(row_coverage(r, rows) != allowed(1 << r) for r in V):
        return False
    return hall(rows)


def canonical_type5():
    pairs = [mask((i, (i+1) % N)) for i in V]
    singles = [1 << i for i in V]
    patterns = []
    for pp in combinations_with_replacement(pairs, 2):
        for ss in combinations_with_replacement(singles, 3):
            a = pp + ss
            if all(sum((blocked(t) >> x) & 1 for t in a) == 2 for x in V):
                patterns.append(a)
    assert len(patterns) == 12

    def canon(a, keep_labels):
        orbit = (tuple(permute(t, k, b) for t in a) for k in V for b in (-1, 1))
        return min(orbit if keep_labels else (tuple(sorted(t)) for t in orbit))

    first = {canon(p, False) for p in patterns}
    second = {canon(q, True) for p in patterns for q in permutations(p)}
    return first, second


def completion5(top, bot):
    possible = tuple(tuple(top[k] for k, s in enumerate(bot) if not (blocked(s) >> y & 1))
                     for y in V)
    assert all(len(row) == 3 for row in possible)
    need = [0] * N
    for y in V:
        for r in V:
            need[r] |= allowed(1 << r) & ~row_coverage(r, possible[y])
    for pure in combinations_with_replacement(NONZERO, 3):
        if not row_degree(top + pure):
            continue
        if any(need[r] & ~row_coverage(r, pure) for r in V):
            continue
        if all(hall(t + pure) for t in possible):
            return True
    return False


def check5():
    first, second = canonical_type5()
    paired = upper = both = 0
    for A, B in product(sorted(first), sorted(second)):
        top_multi = [k for k, a in enumerate(A) if a.bit_count() == 2]
        bot_multi = [k for k, b in enumerate(B) if b.bit_count() == 2]
        ib = blocked(B[top_multi[0]]) & blocked(B[top_multi[1]])
        ia = blocked(A[bot_multi[0]]) & blocked(A[bot_multi[1]])
        if ia or ib:
            continue
        paired += 1
        if not completion5(A, B):
            continue
        upper += 1
        if completion5(B, A):
            both += 1
    print("m=5:",len(first),len(second),"paired",paired,"top completion",upper,"both",both)
    assert (len(first), len(second), both) == (2,120,0)


def check6():
    pairs = [(i,j) for i,j in combinations(NONZERO, 2) if not (blocked(i) & blocked(j))]

    def canon(triple):
        return min(tuple(sorted(tuple(sorted(permute(i,a,b) for i in g)) for g in triple))
                   for a in V for b in (-1, 1))

    types = {canon(t) for t in combinations_with_replacement(pairs, 3)}
    after_degree = 0
    survivors = 0
    for t in sorted(types):
        all_mixed = t[0] + t[1] + t[2]
        if not row_degree(all_mixed):
            continue
        after_degree += 1
        for pure in combinations_with_replacement(NONZERO, 2):
            if not row_degree(all_mixed + pure):
                continue
            if all(slice_ok(tuple(sorted(pure+a+b))) for a,b in combinations(t,2)):
                survivors += 1
    print("m=6:",len(pairs),len(types),"after mixed degree",after_degree,"completions",survivors)
    assert (len(pairs), len(types), survivors) == (36,785,0)


if __name__ == "__main__":
    check5()
    check6()

