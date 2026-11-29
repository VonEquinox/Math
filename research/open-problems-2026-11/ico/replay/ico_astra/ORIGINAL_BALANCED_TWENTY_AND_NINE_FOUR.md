# A balanced four-dimensional section for the original icosidodecahedron needs twenty vertices

**Consequence.** A six-dimensional eleven-vertex outer for the icosidodecahedron with exactly nine nonzero projective transverse directions must have at least **five** collinear triples of directions. Four was the earlier unconditional requirement. There is no symmetry requirement on the outer. Other numbers of directions/other dimensions and the polar shore are not settled by this result, so \(11\leq\mathrm{xc}(P)\leq12\) is unchanged.

## Intrinsic planar optimization over all real slopes

Let \(S\in\mathbb R^{32\times30}\) be the exact facet-by-vertex slack matrix. At each of the thirty vertices the local four-facet circuit gives one linear equation on height vectors. Their common linear space \(H\) has dimension seven because their coefficient matrix has rank twenty-five. All physical slack columns span a four-dimensional subspace \(W\subset H\). Therefore every rank-five subspace of \(H\) containing \(W\) corresponds to one direction \(\beta\in\mathbb P(H/W)=\mathbb RP^2\). There is no assumption that \(\beta\) be algebraic.

For each old vertex \(j\), its four incident facet coordinates have rank three on \(W\). On \(H\) they obey the same local relation. Lift a quotient basis to three ambient height directions; for each \(j\), subtract suitable vectors in \(W\) to annul its three independent incident entries (hence all four). The resulting combinations \(g_j(\beta)\) have the desired quotient and fixed incident zero entries. The candidate height rays that can serve \(S_j\) constitute the nonnegative part of the projective line spanned by \(S_j,g_j(\beta)\). Its two endpoints, up to positive scalar, are
\[
 h_j^+=g_j-m_j S_j,\qquad h_j^-=M_j S_j-g_j,\qquad
 m_j=\min_{i:S_{ij}>0}g_{ij}/S_{ij},\quad
 M_j=\max_{i:S_{ij}>0}g_{ij}/S_{ij}.
\]
Both are nonzero whenever the quotient slope is nonzero. An endpoint is shared between two targets only when its full 32-coordinate rays agree. A non-endpoint has no extra vanishing coordinate beyond those of this one native target, so can serve only that target. The two signed endpoint sets are disjoint since their images in the one-dimensional quotient have opposite signs. A pair of distinct native target lines cannot share two endpoints: equality of projective lines would force \(S_j,S_k\) to be identical projective rays in the hyperplane \(W\).

Make the signed endpoints the vertices of a graph. The thirty targets are edges joining their two endpoints. In each connected component with \(v\) vertices and \(e\) edges the minimum number of heights is exactly \(\min(v,e)\). Choosing all ends or choosing each target separately realizes the stated upper bound. Conversely if a proper set of \(r\) ends is omitted, at least \(r\) edges are incident on it: each component of the induced omitted subgraph has at least one edge leaving it. Their targets need separate singly-serving heights. If every end is omitted, all \(e\) targets need separate heights. A family using points inside a target's line rather than endpoints cannot reduce this lower bound.

**Exact optimum.** In the four projective sign octants write
\[
 \beta=(1-y,\epsilon_1(y-x),\epsilon_2x),\qquad 0\leq x\leq y\leq1 .
\]
This covers the entire real projective plane including vanishing coordinates. Each ratio above is affine in \(x,y\). For each univariate comparison, exact clipping identifies the region where a given ratio is a true minimum/maximum; the lines supporting its ties form a finite arrangement. Analyze all open polygonal cells, edges, vertices and separately every boundary edge of the four triangles (on each boundary enumerate *all* affine ratio collisions). Projective arithmetic is in \(\mathbb Z[\varphi]\) with exact sign, primitive projective normalization and checked integer ranges. The direct verifier constructs actual 32-component nonnegative height rays and compares them up to positive scale. It obtains global minimum **20 in each closed octant**. On every open two-dimensional chamber the sharper exact value is thirty. The second verifier independently clips each candidate tie line by its competitors, tests both sides of each intervening segment with infinitesimal transverse signs, and checks incidence closures to recover the exact same extremal size. If the image of a geometric balanced section has only rank four rather than five, \(W\cap\mathbb R_{\ge0}^{32}\) is the physical homogenized slack cone; all thirty native extremal rays are then necessary. Thus *geometric* balanced four-sections cannot elude the lower bound by a projection rank drop.

## Finishing the nine-direction branch

The complete structural and marked simultaneous-stress reduction for nine directions with precisely four collinear triples is recorded in `ORIGINAL_NINE_FOUR_RANK_TWO.md`. Only configurations with all possible nonzero stress rows annihilating a single actual source direction \(a\) remained. Thus the inverse image of \(\mathbb Ra\) in the six-outer is a balanced four-section; taking its image under the physical affine valid height functions gives the preceding bound \(|V(T)|\ge20\).

For a section by the transverse quotient modulo \(a\), the projected nonnegative barycentric coordinates form a standard simplex slice. Its vertices use a zero projected source (singleton), a pair of opposite collinear projected sources, or a positive triple on three distinct projected lines. The number of such candidates bounds \(|V(T)|\) from above even if the outer has affine dependencies or several candidates map to the same vertex.

1. **Tripled central direction.** The three central slots project to zero. The other eight directions lie two on each of the four distinct lines after contraction. Each pair is oppositely oriented because it belonged to an actual positive three-circuit before projection. There are at most \(3+4+2\binom43=15\) projected positive circuits.
2. **Doubled central direction, all light lines central.** Two zero slots; the projected heavy line has multiplicities \((2,1)\) or \((1,2)\) in the two directions, and each of three other lines has \((1,1)\). There are five opposite pairs. For a triple containing the heavy line the two possible oriented positive circuits have total multiplicity \(2+1=3\), versus \(2\) for the triple avoiding it. The upper bound is \(2+5+3\binom32+2=18\).

Both alternatives contradict twenty. The noncentral split was excluded on every one of forty-seven surviving true native failure orbits by the earlier full numerical certificates. Hence no four-triple nine-direction branch remains.

**Reproduction:** `python3 ico_astra/verify_original_balanced20.py` independently regenerates the input basis and all real projective signs, while `python3 ico_astra/verify_nine_four_rank2.py` verifies the marked closure. Independent direct-vector cell-census files: `original_balanced_all_{0,1,2,3}.log`.
