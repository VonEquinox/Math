# Every possible width-eleven cover must have 176 private cells

## Statement and scope

This applies to **every** width-eleven positive rectangle cover of the regular icosidodecahedron's slack matrix, including covers without any symmetry. A positive entry is *private* if exactly one selected, labeled rectangle contains it. In any putative width-eleven nonnegative factorization, the maximal positive rectangles obtained by enlarging its true rank-one supports obey the same count bounds. Entries private even after enlargement must have been private originally, with the full numerical entry supplied by that one component.

Normalize each facet to height 1: \(S_{fv}=1-n_f\cdot v\), and let \(\phi=(1+\sqrt5)/2\). The ten positive classes, in the order used throughout, are specified by `(number of vertices of the facet, normalized slack value)`:

| index | facet | slack | cardinality |
|---:|---|---|---:|
|0|triangle|\(2-\phi\)|120|
|1|pentagon|\(2-\phi\)|60|
|2|triangle|\(\phi-1\)|60|
|3|triangle|1|120|
|4|pentagon|1|120|
|5|triangle|\(3-\phi\)|60|
|6|triangle|\(\phi\)|120|
|7|pentagon|\(\phi\)|60|
|8|triangle|2|60|
|9|pentagon|2|60|

Every eleven-cover has:

- at least **176** private entries overall;
- at least **84** private entries of slack less than 1;
- at least **71** private entries of the smallest positive slack \(2-\phi\);
- among the 120 triangle entries at that minimum, at least **26** private entries.

These statements are simultaneous. They do not require the labels attaining each pigeonhole bound to be identical. They are inequalities, not assertions that exactly 176 etc. are possible.

## General counting lemma and equality conditions

Let \(T\) be any target subset, with nonnegative weights \(w_e\) on all positive cells, and \(B\ge\max_{e\in T} w_e>0\). Let \(W\) be the maximum total weight of one positive rectangle. Write \(P(T)\) for the number of private members of \(T\), and \(m_e\) for each multiplicity. Pointwise, \(m_e\ge1\) outside \(T\), and \(m_e\ge2-1_{\{m_e=1\}}\) on \(T\). For \(r\) rectangles:
\[
 rW\ \ge\sum_e w_e m_e\ \ge\sum_e w_e+\sum_{e\in T}w_e-\sum_{e\in T:\,m_e=1}w_e\ \ge\ D-BP(T).
\]
Thus \(P(T)\ge\lceil(D-rW)/B\rceil\). Equality at each pre-ceiling inequality respectively requires all selected rectangles to attain the maximum load; for positive-weight cells it requires multiplicity exactly one outside \(T\) and exactly two on nonprivate cells inside \(T\); and all private target cells must have weight \(B\). The ceilings alone give no equality classification. With nonnegative weights it suffices to maximize over maximal positive rectangles.

## Four small integer certificates

Below \(w\) follows the ten-class order above. These weights need not be equal across facet types.

| \(T\) | \(w\) | \(B\) | \(D\) | \(W\) | \(D-11W\) | consequence |
|---|---|---:|---:|---:|---:|---:|
|triangle minimum|35,16,0,0,1,3,0,15,0,5|35|10860|907|883|26|
|both minima|16,16,3,0,0,0,0,9,0,5|16|6780|514|1126|71|
|below 1|30,30,10,0,3,0,0,14,0,10|30|13800|1028|2492|84|
|all positive|17,17,17,14,12,0,0,8,0,16|17|17280|1300|2980|176|

**Independent completeness check.** For each original row, compute its positive column bitmask from the exact geometric slack. Begin with all columns and close under intersection with each of the 32 row masks. For every resulting nonempty set of columns \(C\), take all original rows whose bitmasks contain \(C\). Every maximal positive rectangle arises in precisely this way with a nonempty row side, because its column set must equal the intersection of its participating row masks. This enumerates **1,509,714** distinct nontrivial maximal rectangles. `audit_aggregate.py` reconstructs the geometry from scratch over \(\mathbb Q(\phi)\) and enumerates all these column masks; `all_counts.cpp` evaluates the four integer loads directly on **every** individual rectangle, without any symmetry reduction. Maxima 907, 514, 1028, 1300 are attained by 420, 270, 90, 207 rectangles respectively. `aggregate_orbits.py` independently groups the 1,509,714 rectangles into 13,482 symmetry orbits to find the weights. No owner symmetry is imposed on the cover.

```sh
python ico_astra/audit_aggregate.py
# Expected: the four maxima and integer lower bounds in audit_aggregate.log.
```

## Consequences for actual rank-one terms

1. At least one label has 16 private cells, at least one has 7 minimum-slack private cells, and at least one has 3 triangular minimum-slack private cells (not necessarily all the same label). Since each row and each column has at most six minimum-slack entries, a 7-cell private minimum pattern spans at least two rows and two columns, and cannot be a row or column star.
2. If \(p_k\) is the number of private triangle-minimum cells for label \(k\), \(\sum p_k\ge26\). Convexity on integers gives at least \(\sum_k\binom{p_k}{2}\ge19\) same-label pairs and \(\sum_k\binom{p_k}{3}\ge4\) same-label triples. This is a count of triples, not necessarily four distinct labels.
3. All three-cell candidates are enumerable. Keep exactly those triples whose used rows and columns have no zero crossing; among 120 positions this leaves 155,040 triples. The simultaneous geometric permutations split them into **1,298** orbits. Fixing one of these as one label's private triple is an exhaustive disjunction, not a symmetry assumption on the solution. In 81 of these orbits, propagating the exact equal-product condition already forces at least one additional cell to be paid in full. This propagation asserts *full numerical contribution*; an artificially enlarged, optional support rectangle need not make that cell private. The catalogue distinguishes these.
4. If a term pays the full values at \((i,j),(a,b)\), then it must pay at least \(S_{ij}S_{ab}/S_{aj}\) at \((i,b)\), and analogously at the other cross. If the two normalized lower bounds for distinct labels at the same cell sum to more than one, the factorization is impossible. The running unrestricted search encodes thresholds greater than one half and closures at equality, so it is stronger than a pair-only refined-cover search.

`condition_private.py` fixes a triangular-minimum private cell to the representative (permitted by transitivity of that cell orbit), relabels a component owning ≥3 triangular-minimum private cells to 0, and enforces all four global counts and the certified half-deletion cuts. `augment_capacity.py` adds the recursive equality and joint-half inequalities. This remains a necessary-condition search. A timeout is not an exclusion, a SAT support is not an exact factorization, and the remaining 11-vs-12 gap is not claimed solved.
