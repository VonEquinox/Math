# Joint geometric cycle certificates and exact additive grids

**Scope.** These are necessary obstructions for arbitrary affine lifts of a three-dimensional target, with no group equivariance of a putative factorization. They do not establish that the extension complexity of the regular icosidodecahedron is 12.

## The true common vector unknowns

Work with a homogeneous codimension-c section H, fixed c−1 old slots K whose quotient vectors are independent, and selected full positive circuit columns K+i+j. Dividing the homogeneous quotient by the outer span of K leaves H embedded in a hyperplane. With the transverse coordinate γ normalized to 1 on X_i=q_i/γ_i, the graph of allowable pairs ij is bipartite by sign γ_i. A circuit K+i+j supplies

    X_i − X_j = t_e h_e,        t_e > 0,

oriented from γ_i>0 to γ_j<0, with h_e=(p_e,1) the homogeneous true target vertex. Positivity follows because the two coefficients 1/γ_i and −1/γ_j are positive and cancel the transverse scalar, hence are positively proportional to the actual circuit coefficients after killing K. If the original target does not lie in its usual chart, its own positive homogeneous chart works just as well.

For **every** edge cycle, the signed sum of t_e h_e vanishes. Conversely, if the same positive t_e simultaneously close all the cycles, define node potentials by path integration on each connected component; all edge equations hold. If D is an oriented fundamental-cycle matrix, the exact linear system on the t_e has entries

    R[(cycle c, coordinate d),e] = D[c,e] h_e[d].

Every admissible mapping satisfies R t = 0 with every t_e>0. A single cycle only tests intersection of its two alternating relative interiors. The intersection of these *different positive solution cones* cannot be replaced by independent checks. Full column rank over one split prime of Q(φ) on any cycle block is an exact infeasibility certificate; support values are reduced in their existing positive normalization, and no conclusion is inferred from rank deficiency modulo that prime.

## Twelve explicit P vertices: why independent cycle checks fail

Take four internally vertex-disjoint three-edge paths with common start and end; there are exactly six simple cycles, one for each two paths, all of length six. This is an actual single-anchor source pattern on eleven slots: b_0=(1,0), five upper vectors (−1,1), five lower vectors (0,−1). In each three-edge path list the assigned target vertices of P in traversal order:

| path | target blow-up-free vertex indices |
|---|---|
| 1 | 14, 3, 23 |
| 2 | 19, 25, 1 |
| 3 | 5, 26, 18 |
| 4 | 9, 21, 11 |

Write the common endpoint difference as α h_a−β h_b+γ h_c in each indicated path. The four three-target spans have normals N_1,...,N_4 in homogeneous R⁴. Computing them as signed 3×3 minors in the golden integers gives

    det(N_1,...,N_4) = −3968 − 6400 φ ≠ 0.

Thus the common difference would have to be zero. None of the four triples is linearly dependent, so every edge scale must be zero: already the 12×12 system from any three independent cycles has rank twelve. Yet every one of the six individual cycles has an explicit relation with all six coefficients strictly positive. The small file gale_joint_cycle_positive_relations.json gives all six such vectors in Q(φ); verify_joint_cycle_direct.py validates each componentwise (as well as the determinant) without the exhaustive signed-plane catalog. Separately gale_joint_cycle_witness.py uses exhaustive relative-interior separation and computes both exact and modular ranks. These twelve vertices do not pass all additional private/facet constraints; the rigorous separation is specifically between **all individual cycle checks** and **shared cycle checking**, not a claim that every other pruning test misses this partial assignment.

## Sharp three-row homogeneous grids

A 3×k complete bipartite subgraph gives distinct target vertices with t_ij(p_ij,1)=u_i+v_j, all t_ij>0; thus the following caps apply to all eligible anchor graphs in **every** quotient configuration, not only to repeated rays. They also apply to a repeated actual ray and its common completions separately.

For two fixed rows a,b, all chords from p_aj to p_bj pass through the same projective exterior center [u_a−u_b], with points at infinity allowed. The equality is of homogeneous vectors and uses positive-minus-positive coefficients; target vertices ensure unequal endpoints. The same is true on the other shore for each two columns. A complete 2×2 additionally has its precisely labelled alternating diagonals crossing in their interiors, since w_aj+w_bj'=w_aj'+w_bj is a positive relation. A target vertex set has no three collinear, so the chords meeting any nonendpoint center form a partial involution M_X. For three fixed rows their pairwise centers X,Y,Z are distinct (three vertices on a line is impossible), and every column has form (i,M_X(i),M_Y(i)) with M_Z(M_X(i))=M_Y(i). The following enumeration is exhaustive:

1. Tabulate all finite and infinite intersections of target chords in Q(φ) from the actual target vertex coordinates. Retain the exterior centers with ≥3 incident chords.
2. For every unordered choice X,Y, assemble columns satisfying the displayed identity for each admissible Z. Each truly realizable three-row grid occurs, up to relabelling its rows. Between two columns require six distinct target vertices, all three prescribed 2×2 diagonal crossings, and a single exterior center for their three horizontal chords.
3. Enumerate every clique of size ≥3 in each resulting column graph. Quotient by verified geometric symmetry only to speed replay, never to impose symmetric source or lifts.
4. Given such a grid set t_00=1. For each of the 2×(k−1) rectangles from the first row and first column, solve its unique signed 4-column dependence, with strictly positive factors. All shared scale values must agree. Conversely agreement is sufficient for a homogeneous additive grid: every w_ij=w_i0+w_0j−w_00. All candidates passing step 2 happened to pass exact scaling; it is verified, not presumed.

| target | H₃ × row × column permutation orbits of true 3×3 | 3×4 | 3×5 | 3×6 or larger |
|---|---:|---:|---:|---:|
| P (30) | 6 | 3 | 0 | 0 |
| P° (32) | 10 | 2 | 1 | 0 |

Further rows are also classified completely. Once the first three rows are fixed, an additional row has difference D=w_new,j−w_0,j constant in j. Try every ordered pair of remaining target vertices in its first two columns: their required scales are uniquely determined from their difference w_0,1−w_0,0. The resulting D determines all other target vertices in that row; retain only positive scales and pairwise distinct target vertices. Choose all compatible disjoint additional rows. P has **two** orbits of 4×4 grids and no grid with five rows and three columns. P° has **no** 4×4, and its single 3×5 type has no possible fourth row. With just two rows every chord of one exterior pencil can be oriented and positively normalized so that the difference equals the same representative of its center, hence the maximum column counts are exactly 13/12 (including infinity). For three or more rows the above caps are thus sharp local capacities. These are facts about this target's finite homogeneous configuration, not assertions that a full width11 section exists.

Replay: gale_chords.py 30 and 32; gale_target_three_grids.py 30 and 32; gale_grid_extension.py 30 and 32. Exact representatives and scale factors: gale_affine_grids30.json, gale_affine_grids32.json, gale_larger_grids30.json, gale_larger_grids32.json. New source-code necessary predicates: gale_anchor_rank.hpp plus the gale_holo* programs. On true 5- and 6-dimensional positive controls all full mappings remain admissible.
