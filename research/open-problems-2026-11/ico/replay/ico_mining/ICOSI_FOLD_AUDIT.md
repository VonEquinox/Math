# Icosidodecahedron: exact signed-coordinate decomposition and a restricted H3 folding audit

**Scope.** The exact linear extension complexity has not been decided here. [Engel–Kalinowski–Schymura](https://arxiv.org/html/2610.11950v1#S5.SS7), Table 5, report ordinary rectangle covering number 11 and the gap \(11\le\operatorname{xc}(P)\le12\); they could not resolve the refined covering bound. [Baeckelant–Vandaele–Gillis](https://arxiv.org/html/2605.14058v2#A1.SS3) give exact width-12 factors. The following provides a shorter analytic derivation of width 12 and makes its limitations precise.

## 1. Coordinate-sign folding gives an exact twelve-term decomposition

Let \(\phi=(1+\sqrt5)/2\). In one standard scale and orientation the vertices are
- \(2\phi e_i,-2\phi e_i\) for \(i=1,2,3\);
- the three cyclic permutations of \((\pm1,\pm\phi,\pm\phi^2)\), with independent signs.

One may equivalently identify the scaled vertex set as the 30 roots of \(H_3\) and take its convex hull. The set is invariant under every coordinate sign change. Normalize each facet inequality to \(n\cdot v\le1\), so its slack is \(S(n,v)=1-n\cdot v\). For scalar \(z\), put \(z_+=\max(z,0)\), \(z_-=\max(-z,0)\). Directly:

$$
S(n,v)=1-|n|\cdot|v|
+2\sum_{\ell=1}^3\bigl(n_{\ell,+}v_{\ell,-}+n_{\ell,-}v_{\ell,+}\bigr).
$$

The six correction terms are rank one and nonnegative. The residual is nonnegative: since vertex sign changes preserve the set, \( |n|\) is also an outer inequality normal with constant 1, and \( |v|\) belongs to the vertex set. The residual depends only on \(|v|\), and there are exactly six such vectors (three positive axis vertices and the three positive cyclic permutations); a separate column indicator factors each, so \(\operatorname{rank}_+(S)\le12\).

A rational-field verifier constructs all supporting planes by all \(\binom{30}{3}\) triples of vertices, exactly finds 20 triangular and 12 pentagonal faces, and checks all 960 original entries against the twelve explicit outer terms. All computations are in \(\mathbb Q(\phi)\) with exact signs.

## 2. The six-column residual really needs six terms

Use the six columns in order \(X,Y,Z,A,B,C\), where \(X,Y,Z\) are the three positive axes and \(A=(1,\phi,\phi^2), B=(\phi,\phi^2,1), C=(\phi^2,1,\phi)\). Set \(\alpha=2-\phi>0\), \(\beta=\phi-1>0\). Seven normal types remain after absolute values. For example the first two of the following rows correspond to normals \((\beta/2,\alpha/2,0)\) and \((\beta/2,0,\phi-3/2)\), respectively; their cyclic analogues and \((\alpha/2,\alpha/2,\alpha/2)\) yield the other rows. The matrix is

$$
\begin{pmatrix}
0&\alpha&1&\alpha&0&0\\
0&1&\beta&\alpha&\alpha&0\\
1&0&\alpha&0&0&\alpha\\
\beta&0&1&\alpha&0&\alpha\\
1&\beta&0&0&\alpha&\alpha\\
\alpha&1&0&0&\alpha&0\\
\alpha&\alpha&\alpha&0&0&0
\end{pmatrix}.
$$

One obtains a six-cell fooling set by using, in row order, columns \(Y,B,Z,A,C,X\) respectively in rows 1 through 6. Each indicated cell is positive. Looking at any two of them, at least one cross entry is zero; thus a single positive support rectangle covers no more than one indicated cell. The residual has ordinary and refined rectangle covering numbers, and nonnegative rank, all equal to 6. In particular, leaving the six coordinate correction terms unchanged and modifying **only** the residual cannot save one term. This does not imply that width 11 is impossible by other factorizations or by reoptimizing the correction terms.

## 3. More general root folding

Let \(r\) be one of the 15 root directions, and write \(F_r(x)=x\) if \(r\cdot x\ge0\), and otherwise \(F_r(x)=x-2r(r\cdot x)/\|r\|^2\). Reflection preserves the vertex set and the normalized facet-normal set. For any two selected sets of normals and vertices, the same proof gives

$$
1-n\cdot v=(1-F_r(n)\cdot F_r(v))
+\frac{2}{\|r\|^{2}}
\left((n\cdot r)_+(v\cdot r)_-+(n\cdot r)_-(v\cdot r)_+\right).
$$

Each of the last two outer products costs one if nonzero and zero if identically zero. Equal folded rows or columns are identified but can be replicated when lifting a factorization back. Therefore a post-fold state is exactly a pair of index sets from the 32 normals and 30 vertices. Search these finite states by shortest accumulated correction cost. Directions of either sign are equivalent under reflection in that plane; the action of the full 120-element group gives canonical states and preserves both further possible moves and residual nonnegative rank. No assumption of commutativity is made. An apparent zero-cost move is searched if it changes the state.

The actual exact enumeration under cost at most 11 has the following state counts. “Closed” means these particular residuals cannot finish using \(11-d\) or fewer further rank-one terms.

| Correction cost \(d\) | Canonical states | Closed by |
|---:|---:|---|
| 0 | 1 | Original problem, not claimed |
| 2 | 1 | None; \(20\times17\) remains |
| 4 | 4 | Refined cover for \(12\times10\), \(14\times11\); third state contains a group image of the \(14\times11\) case as submatrix. The \(15\times12\) case is excluded by the exact weighted refined-cover certificate below. |
| 5 | 2 | Refined covering, both |
| 6 | 16 | Refined covering, all |
| 7 | 14 | Refined covering, all |
| 8 | 55 | Ordinary rank, all |
| 9 | 47 | Ordinary rank, all |
| 10 | 69 | Ordinary rank, all |
| 11 | 48 | Ordinary rank, all |

The group-arithmetic verifier constructs reflection permutations directly, verifies all images exist in the respective sets and verifies closure gives 120 elements. The state count is conditional only on using these root reflections and representing their correction as the displayed nonzero terms. It does not assert any general \(11\)-term factorization must come from a fold.

A small refined-cover check is an integer multicover on maximal rectangles supported on positive entries. Each positive cell demands one selected rectangle. For any two cells with positive strict \(2\times2\) cross-product difference, the union of rectangles meeting either cell demands two. Extending to maximal rectangles cannot weaken coverage. Each recursive branch selects one rectangle touching an unsatisfied constraint; repetitions are allowed for indexed rectangles. The remaining deficits decrease by one precisely where the chosen rectangle touches. A family of constraints with disjoint rectangle choices provides a rigorous lower bound given by its total deficit. The accelerated verifier also removes a branch whose touched constraints are a subset of those touched by a different candidate in the branch. Such replacement is safe because repetitions are allowed. A timeout is unknown, not exclusion.

Numerical low-rank trials on some small residuals were not used for any lower bound.


## Reproduction and checkpoint

From this directory, with Python assertions enabled:

~~~
python3 construct_ico.py
python3 replay_scope.py
~~~

The full replay checks 257 canonical states and strictly
closes 255 with cost budget 11. The sole nontrivial folded state mask that
remains is `(d,facet_mask,vertex_mask)=(2,393967375,72931325)`. The unfolded problem is the other remaining state.
Representative bitmasks are tied to the ordering from `construct_ico.py`.
Audit output `replay_scope.log` records completed checks; the optional
`residual_rrcb_long.log` and `smt_scout.log` are progress, not certificates
for any unclosed state. If the latter solver returns UNSAT it still needs an
independent proof or exact replay for a certificate claim.


## Exact weighted refined-cover certificate for the 15-by-12 residual

The cost-four residual with masks `(121308943,68703189)` has 528 maximal
rectangles. A 2 KiB certificate in `rrcb_cost4_weights.json` attaches positive
integer weights to 109 constraints, each identified by the cell it covers
or the two specific cells of a strict determinant comparison. Enumerating
all maximal rectangles directly from exact field arithmetic shows that the
weighted load of any one rectangle is at most 1,000,003, while the total
weighted quotas add to 7,581,986. Seven rectangles cannot pay for them:
(7,581,986>7cdot1,000,003). Consequently this residual needs at least eight
refined-cover rectangles, independently of any numerical optimizer used to
find weights. Replay with:

~~~
python3 verify_rrcb_ico_dual.py rrcb_cost4_weights.json
~~~

As a second check, `rrcb_export.py 4` regenerates the constraints, then
`rrcb_exact.cpp` independently searches all options through monotone integer
branching. It closed this case at 974,699 recursive nodes. The compact
weighted witness suffices by itself and is faster.

The open cost-two residual has 5,590 maximal rectangles. Its fractional
refined-cover LP converged numerically near 8.16017, and did not give the
threshold 9. A remaining exact nine-cover (or impossibility) requires a
stronger argument. Since the original rectangle covering number is 11, every
candidate nine-cover of the cost-two residual is minimal and every label
must have a private positive cell; otherwise adding the two correction
rectangles would give a ten-cover of the original matrix.
