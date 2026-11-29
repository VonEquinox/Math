# Complete P-shore obstruction in outer dimension five

**Computer-assisted theorem.** The regular icosidodecahedron (P) is not an affine three-dimensional section of any five-dimensional bounded polytope (Q) with at most eleven vertices. No symmetry or genericity condition is imposed on (Q) or on the cut. By polarity (P^\circ) cannot be an image of a five-dimensional bounded polytope with at most eleven facets. This is **not** the assertion that (P) has no such projection, or that (P^\circ) has no such section. The unrestricted extension complexity of (P) is still known here only to be 11 or 12.

### 1. Full and deficient section vertices
Write (b_i\in\mathbb R^{D-3}) for the quotient of the i-th outer vertex modulo the section, centered so the section maps to 0. A target vertex can be assigned a normalized minimal positive dependence among the (b_i) (a vertex of the barycentric source). Call it *full* if some such preimage spans the whole quotient. This property is existential: a vertex with both full and deficient lifts always counts as full.

Every original facet slack functional extends from the section to a supporting functional on (Q), with nonnegative evaluations (u_{fi}) at the outer vertices. When the target vertex has a full circuit, every local linear dependence among its incident facet functionals also holds on the whole extended space: it vanishes on the section and on the spanning full-circuit quotient vectors. Specifically, identify the 30 target vertices of (P) with the edges of the ordinary icosahedron. Write an old edge as `vw|fg`, with old vertices v,w and old triangular faces f,g. The 32 facet functionals of P are indexed by these 12+20 objects. Scale each facet inequality to offset 1. The four normals of the incident inequalities are the corners of a rhombic face of the polar; hence the local dependence on a label is exactly
```
u_f + u_g = u_v + u_w.
```
This integer balance can alternatively be checked against every original golden-field slack entry. If the target vertex is deficient, the failure of this balance is the value of a linear functional on the quotient; this functional still vanishes on the quotient span of its actual positive circuit. This last observation is what couples the 2×3 exceptions below.

### 2. At least six deficient target vertices in any dimension
Let A be the matrix of 30 local equations, one per target vertex. The rank of A is 25; after dropping indices D the compatible factor columns lie in `Γ_D=ker A_[V∖D]`. A 5-dimensional vector space of dependencies among the 30 rows implies that the dimension of Γ_D, and which missing rows are actually necessary, can be computed using a 30-vector stress matroid of rank 5. Dropping a coloop of this stress restriction cannot change Γ_D. After discarding all such coloops it suffices to test the unions of minimal stress dependencies contained in D.

Up to the exact simultaneous H₃ symmetries of the target, the numbers of genuinely distinct stress-active index sets of sizes 2,3,4,5 are respectively `1,4,19,94` (raw counts `15,160,1065,8664`). Each was checked using only Q(φ) linear algebra, rational counting weights, and strictly positive Farkas coefficients. The local-covector factoring out the quotient does not put any symmetry assumption on the outer or on a factor.

For each index set the finite verifier enumerates the linear closures of the incidence blocks of a tentative label, discarding a proper candidate whenever a strictly positive combination of restricted coordinate forms forces one or more additional zero entries. For any label its positive original cells lie in one of the resulting rectangles. Nonnegative rational weights on original positive cells (and, where explicitly indicated, one-per-target label occupancy) have weight at most one per such label and total target demand exactly 12 in 117 cases, or (143/12) in one size-five case. The occupancy requirement used here is only one, so no unverified fullness assumption is present outside the listed missing constraints. Either demand is strictly above eleven. Mod-p full rank is used only in the one sound direction; every proper flat used to translate support zeros is checked for equal rank in characteristic zero. The final certificates, including rational/golden positive annihilators, replay without invoking optimization. See FULL_VERTEX_DEFORMATION.md.

**Conclusion of this step:** any hypothetical width-eleven P-shore section must have ≥6 target vertices *none of whose circuit lifts is full*, regardless of outer dimension.

### 3. Complete rank-two quotient classification
For (D=5) the quotient vectors lie in the plane. Every minimal positive circuit is either a zero singleton, an opposite signed pair on a common projective line, or a surrounding triple. The previously verified one-zero bound and pair-survival constraints apply to these genuine supports, not to a perturbation. The signed angular census and identical positive-circuit dictionary reduction are described in NONUNIFORM_GALE.md. They give 1,611 distinct candidate dictionaries (some represent many different angular metrics). `five_dimensional_P_dictionaries.dat` is the portable 30-target subset. Since 30 distinct targets need distinct chosen source circuits, the total number (N) of all source circuits is at least 30. The exhaustive necessary-condition geometry search in NONUNIFORM_GALE.md, JOINT_GEOMETRIC_CYCLES.md and PRIVATE_HOLONOMY.md excludes all dictionaries with (N≤35); each keyed result is an exact finite NONE, not a timeout.

Among all dictionaries with (N≥36), the numbers with 0 through 6 deficient circuits (singleton or opposite pair) are `50,117,215,215,190,57,8` respectively, and none have more than 6. Step 2 therefore leaves precisely eight dictionaries, 4/3/1 at (N=36,37,38), spanning 16/9/1 raw angular types. Every one of their six deficient circuits is an opposite pair from the same projective line with two slots on one ray and three on the opposite ray. Since all six have to be used at distinct genuinely deficient target vertices, every other target vertex is full.

### 4. The single-line 2×3 endpoint
For any of those five slots i, the entire column (u_{:i}) actually satisfies **all thirty** balance equations, including the six potentially missing ones: the quotient residual of each missing equation annihilates the line common to its positive circuit. Thus all five columns used on these six target vertices belong to `Γ_emptyset∩R⁺³²`.

Let (p_{ij}), (i=1,2, j=1,2,3), denote the six distinct target points indexed by the opposite pairs of slots. Rescale the two outer rays by the inverse of their positive quotient magnitudes. In homogeneous coordinates their barycenters satisfy
```
λ_ij (p_ij,1) = X_i + Y_j,     λ_ij>0.
```
Consequently the three chords joining (p_{1j}) to (p_{2j}) share the fixed projective point ([X_1-X_2]). It is at infinity for parallel chords; otherwise it lies outside all three segments because the two homogeneous coefficients in the difference have opposite signs. Distinct target endpoints rule out zero difference or a point endpoint. Conversely the sign-compatible orientation of each chord at such a center allows a positive pair of scales; only the necessity is needed.

Pair every pair of the 435 chords of the exact 30-vertex golden-coordinate P; retain each finite exterior or infinite meeting of disjoint chords. At centers supporting ≥3 chords take every triple and orient each using the common homogeneous difference. This exhausts 5,270 target grids up to row/column permutations, or 91 H₃ orbits. For each one, some positive cell ((f,p_{ij})) has the following conflict: a row-i label must vanish on every facet incident to any of the three row-i targets, and a column-j label must vanish on every facet incident to the two column-j targets. In the fixed original Γ cone, **both** sets of constraints force (u_f=0). These are the only two slots hitting (p_{ij}), contradiction. Among 182 checks, 158 are immediate exact row-span zeroes; the other 24 have explicit strictly positive-coefficient linear annihilation certificates in Q(φ). E.g. `H_f + ∑a_k H_k=0` with (a_k>0), for coordinate forms restricted to the imposed zero space; nonnegativity forces (u_f=0). No numerical feasibility assertion is required here.

### Reproduce
```sh
# Optional: regenerate the angular census and compare the portable target dictionaries.
g++ -O3 -std=c++17 ico_astra/gale_degenerate_catalog.cpp -o /tmp/ico_galedegen
/tmp/ico_galedegen 30 /tmp/ico_degen30.list
python3 ico_astra/gale_degen_reduce.py 30
cmp /tmp/ico_degen30_unique.list ico_astra/five_dimensional_P_dictionaries.dat

# Recompute geometric exterior/infinite chord centers, then verify every failed grid.
OPENBLAS_NUM_THREADS=1 python3 ico_astra/gale_degenerate_grid6.py
OPENBLAS_NUM_THREADS=1 python3 ico_astra/verify_degenerate_grid6.py replay

# Full original-shore proof, including all exact Γ arithmetic:
OPENBLAS_NUM_THREADS=1 python3 ico_astra/verify_five_dimensional_P.py --full
```
The final command reads the independently reproducible original low-N CSP logs, whose regeneration requires the geometric tables and exact DFS sources described in the cited local notes. Neither a floating LP optimum, a cached symmetry count alone, nor a proof for the opposite shore replaces it.
