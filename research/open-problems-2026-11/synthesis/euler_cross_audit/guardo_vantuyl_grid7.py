"""Independent prime-field check of the 7×7 punctured-grid obstruction.

Uses only univariate Lagrange inversion on each coordinate axis and the
Cartesian highest-layer constraints from the white-point normal form.
It does not use the general-position bivariate residue implementation.
"""

import numpy as np

p, h = 251, 36
ax = [212, 189, 110, 44, 87, 49]
ay = [179, 98, 143, 44, 18, 1]


def conv(a, b):
    out = [0] * (h + 1)
    for i, x in enumerate(a):
        if x:
            for j in range(h + 1 - i):
                out[i + j] = (out[i + j] + x * b[j]) % p
    return out


def lagrange_axis(reciprocals):
    # For s=x*U(x), inverse X(s) has [s^n]X(s)^j=(j/n)[x^(n-j)]U(x)^(-n).
    inverse_u = [1] + [0] * h
    for t in reciprocals:
        inverse_u = conv(inverse_u, [pow(t, j, p) for j in range(h + 1)])
    series = [[1] + [0] * h] + [[0] * (h + 1) for _ in range(5)]
    power = [1] + [0] * h
    for n in range(1, h + 1):
        power = conv(power, inverse_u)
        for j in range(1, min(n, 5) + 1):
            series[j][n] = (j * pow(n, -1, p) * power[n - j]) % p
    return series


X, Y = lagrange_axis(ax), lagrange_axis(ay)
cols = [(a, b) for a in range(h) for b in range(h - a)]
mat = []
for a in range(6):
    for b in range(6 - a):
        if a + b == 0:
            continue
        for i in range(a, h - b + 1):
            j = h - i
            mat.append([X[a][i-c] * Y[b][j-d] % p if i >= c and j >= d
                        else 0 for c, d in cols])
A = np.array(mat, dtype=np.int32)
assert A.shape == (670, 666)
for i in range(A.shape[1]):
    cand = np.flatnonzero(A[i:, i])
    assert len(cand), (i, "unexpected rank deficiency")
    j = i + int(cand[0])
    A[[i, j]] = A[[j, i]]
    A[i, i:] = A[i, i:] * pow(int(A[i, i]), -1, p) % p
    A[i+1:, i:] = (A[i+1:, i:] - A[i+1:, i, None] * A[i, None, i:]) % p
print("PASS: on distinct positive reciprocal coordinate sets, 670 × 666 has rank 666 mod 251.")
