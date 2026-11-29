# The square, three swapped pairs, and singleton cannot be the eleven native failures

**Actual scope.** On the original (not polar) six-dimensional 11-vertex section model for the regular icosidodecahedron, consider nine distinct true directions and exactly six collinear triples. The viable labels would consist of two same-signed doubled axes \(a,b\), seven singles and no zeros. The four-rich-line case has already been excluded in ORIGINAL_NINE_SIX_NO_FOUR_RICH_LINE.md. Of the 3,018 signed support dictionaries with six distinct 3-point rich lines, 2,046 have eleven positive short circuits with multiplicities \(4,2,2,2,1\). **All 2,046 are impossible.** This is not an exclusion of all six lines, or of rank eleven in general.

## 1. Marked square and support stresses

Every one of these eleven circuits must represent a different genuine failed original balance, by the all-dimension proof in ELEVEN_FAILED_BALANCES.md. In the rank-three quotient a genuinely failed row \(v\) defines a nonzero linear form \(\beta_v\) whose kernel is the rank-two direction flat \(F_v\) of the selected source triangle; all other rows have zero residual. Fix a nonzero axis vector \(g\). In the physical row-dependency matrix \(K\) of size 30×5, one always has
\[
\sum_{v:\,g\notin F_v}\beta_v(g)\,K_{v,*}=0,
\qquad\beta_v(g)\ne0\text{ on this entire support}.
\]
Thus each complement of the marked lines through \(g\) must be the support of an actual kernel vector. For any finite proposed set of distinct rows \(J\), this is equivalent to none being a coloop in that set. Indeed the kernel cannot be contained in the union of finitely many proper coordinate hyperplanes over the reals, unless it is contained in one; equivalently removing each one row leaves the rank unchanged.

The heavy triple \(a,b,c\), with \(c\) single, gives a physical four-cycle \(S\) toggling the two occurrences of \(a\) or \(b\). Each two-mark group is on a distinct light line containing exactly one of \(a,b\); the singleton \(f\) is on neither. If all three pairs use the same axis, take that axis for \(g\): the formula then leaves the isolated \(K_f\), impossible. Rearrange the axes so that the pairs on \(a\) are \(C,D\), and that on \(b\) is \(E\). These are the only possibilities; an independent audit of all 2,046 source records finds the split two against one in every one. Therefore the three-set \(E\cup\{f\}\) and the five-set \(C\cup D\cup\{f\}\) each support a kernel vector with all coefficients nonzero.

The homogeneous same-axis swap argument of ORIGINAL_NINE_SIX_NO_FOUR_RICH_LINE.md shows that each pair of matched native endpoints lies on a line through the same genuine exterior or ideal pole for the corresponding axis. The pole for \(a\) must carry at least four distinct native chords (two in \(S\) and one each in \(C,D\)); that for \(b\) costs at least three (two in \(S\) and the \(E\) chord). The existence of a physical order-120 symmetry acts only on the target coordinates; the source is never symmetrized. The exhaustive independent native audit uses two different paths:

1. First preassemble the full native pole table and equitable ordered-pair table. Construct all disjoint alternating square and pair matches; test the full nonzero three- and five-point stresses by exact rank and canonicalize the survivors. There are 6,624 partially labelled configurations before the five-row test (with some orbit multiplicities) and 1,580 afterward; orbit closure contains 28,080 complete configurations, of exactly 306 orbits.
2. Start fresh from 30 exact regular golden-coordinate vertices, all 435 chords and all pairs of disjoint chords. Check exact projective concurrence and externality; include parallel chords' ideal point, exclude finite interior intersections, ignore skew pairs. Of the exterior poles carrying at least three chords, exactly 140 have degree three, 30 have four, 72 have five and 15 have thirteen. Enumerate their ordered pairs using the actual native permutation group, not the earlier pair table. Reconstruct the alternating four-cycle, the two \(a\) pairs, the \(b\) pair and the singleton. For the three- and five-target subsets compute rational nullspaces independently of the first rank code. The exact same 306 labelled orbit keys result.

## 2. Joint source capacity

Put \(J= S\cup C\cup D\cup E\cup\{f\}\) (all eleven actual failures), \(J_a=E\cup\{f\}\), \(J_b=C\cup D\cup\{f\}\), \(J_c=J\setminus S\). The true shapes (source-facet height columns) and the true coefficient supports obey the following necessary role menus:

| Actual role | Count | Balance cone | True positive marks required | True coefficient marks excluded |
|---|---:|---|---|---|
| axis \(a\) | 2 | \(\Gamma_{J_a}\) | none imposed | \(J_a\) |
| axis \(b\) | 2 | \(\Gamma_{J_b}\) | none imposed | \(J_b\) |
| heavy singleton \(c\) | 1 | \(\Gamma_{J_c}\) | all four of \(S\) | \(C\cup D\cup E\) |
| six outside slots | 6 | \(\Gamma_J\) | none imposed | \(S\) |

No other light line through \(a\) or \(b\) can also contain \(c\), since it would share two points with the heavy line. The singleton's subset is *not* forced on \(c\). The coordinate cones follow by evaluating the genuine residual at the actual source directions. All ownership marks follow from the chosen minimal support of the true native target, not an enlargement of a candidate rectangle.

For each role enumerate the exact extreme rays of its cone, and all native admissible rectangular envelopes after imposing the required target zero heights. Keep envelopes containing all forced marks; then subtract forbidden coefficient columns. Do not force any remaining optional positive entry. Fourteen orbits have no eligible nonzero menu in at least one required role. The other 292 have an explicit sparse positive rational cell weight whose demand \(W\) exceeds even the relaxed eleven-label budget:
\[
W>2M_a+2M_b+M_c+6M_o,\qquad
M_i=\max_{R\text{ in role }i}\sum_{(v,w)\in R}\omega_{vw}.
\]
Coverage by the true rank-one labels would require the reverse weak inequality. Weights are proposals; a second exact double-description algorithm independently recomputes every height envelope and checks the rational sums without any LP.

**Reproduce.** From the workspace:

    OPENBLAS_NUM_THREADS=1 python3 ico_astra/verify_nine_square2211.py
    for k in 0 1 2 3; do OPENBLAS_NUM_THREADS=1 python3 ico_astra/verify_nine_square2211.py "$k" 4; done

The first command rebuilds the physical catalogue; the next four independently check all numerical/empty-menu certificates. Proofs and logs: nine_intersect/square2211_ind_geometry.log, square2211_indq[0-3].log, square2211_q[0-3].log, square2211_quota/*.json; first-pass scripts nine_six_square_2211.py and nine_six_square_quota.py. The separate 2,046-ID source crosswalk is nine_intersect/closed_square2211_ids.dat; it comes from the actual rank/circuit representative list and is not inferred from a numerical tolerance.
