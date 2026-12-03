from itertools import combinations, product
from math import comb, isqrt


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def add9(a, b):
    return (a + b) % 3 + 3 * ((a // 3 + b // 3) % 3)


def multiply9(a, b):
    x, y = a % 3, a // 3
    z, w = b % 3, b // 3
    return (x * z - y * w) % 3 + 3 * ((x * w + y * z) % 3)


def root_counts(q, points):
    assert len(points) == len(set(points)) == 10
    if q == 9:
        assert all((x * x + 1) % 3 for x in range(3))
        add = [[add9(a, b) for b in range(q)] for a in range(q)]
        mul = [[multiply9(a, b) for b in range(q)] for a in range(q)]
    else:
        assert prime(q)
        add = [[(a + b) % q for b in range(q)] for a in range(q)]
        mul = [[(a * b) % q for b in range(q)] for a in range(q)]
    counts = [0] * 5
    for coeffs in product(range(q), repeat=5):
        if not any(coeffs):
            continue
        zeros = 0
        for u in points:
            if u is None:
                value = coeffs[-1]
            else:
                value = 0
                for a in reversed(coeffs):
                    value = add[mul[u][value]][a]
            zeros += value == 0
        assert zeros <= 4, (q, coeffs, zeros)
        counts[zeros] += 1
    assert sum(counts) == q**5 - 1 and counts[4] > 0
    return counts


def vertex_cap(facets, dimension):
    j, odd = divmod(dimension, 2)
    if odd:
        return 2 * comb(facets - j - 1, j)
    return comb(facets - j, j) + comb(facets - j - 1, j - 1)


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization.")
    points = {9: tuple(range(9)) + (None,), 11: tuple(range(10))}
    for q, sites in points.items():
        print(f"F_{q}: nonzero polynomial counts {root_counts(q, sites)}")

    cases = [(200, 211, 9, 290, 290, 145),
             (206, 211, 9, 296, 298, 149),
             (256, 257, 11, 366, 370, 185)]
    for m, p, q, rectangles, facets, expected_d in cases:
        assert prime(p) and p % 2 == 1 and m < p and p**2 <= q**5
        for h in (1, 2):
            colors = {(sum(s) % p, sum(x*x for x in s) % p)
                      for s in combinations(range(1, m + 1), h)}
            assert len(colors) == comb(m, h)
        assert rectangles == m + q * len(points[q]) <= facets
        dimensions = range(2, (facets + 1) // 2 + 1)
        cap, at = max((vertex_cap(facets, d), d) for d in dimensions)
        assert at == expected_d and cap < comb(m, m // 2)
        print(f"m={m}: cover <= {rectangles}, rank >= {facets + 1}")
        print(f"  maximum vertex cap = {cap} at dimension {at}")


if __name__ == "__main__":
    main()
