# A 20-point difference body for the regular icosidodecahedron, and its four-dimensional deformation cone

Let P be the regular icosidodecahedron, centered at the origin. There is an explicit convex polytope A with 20 vertices such that

```
P = A − A = {x−y : x,y∈A}.
```

Twenty is the least possible number of vertices of A. More generally, modulo translations, the cone of weak Minkowski summands of P has dimension four, and its section by fixed difference body is an icosahedron. This does **not** decide whether the extension complexity of P is 11 or 12.

## The four-line geometric construction

Let τ=φ−1 so τ²=1−τ. Choose the outward axis of any pentagonal face, and let V₊ be the ten vertices strictly above its central perpendicular plane. There are also ten vertices below and ten in that plane. Then
```
A = conv(τ V₊ ∪ (−τ² V₊)).
```

Here is a short proof of the equality A−A=P. Differences of different layers have the form ±(τp+τ²q) with p,q∈V₊; these are convex combinations lying in P and give all twenty nonequatorial vertices when p=q. For the same layers it suffices to prove τ(p−q)∈P, since 0≤τ²≤τ. Normalize every facet functional n so that max_P n=1. Two facts about the regular polyhedron are enough: (i) no facet crosses the equator onto both *open* sides (the decagonal equator follows edges); (ii) if a vertex is not in a facet n=1, then its height is at most τ. For (ii) the complete height sets are ±1,±τ,0 at a pentagonal facet, and ±1,±τ,±τ²,0 at a triangular one. Consequently V₊ cannot hit both n=+1 and n=−1, hence max_{V₊}n−min_{V₊}n≤1+τ=φ. This proves the required same-layer bound for every supporting halfspace.

Finally every equatorial vertex is a same-layer difference. In the explicit coordinates below take axis (0,−φ,1). The two positive vertices p=(0,0,2φ) and q=(−φ,−1−φ,−1) satisfy τ(p−q)=(1,φ,1+φ), an equatorial vertex. The fivefold rotations and central negation give all ten. Thus all of V(P) is attained. The two supporting-height facts, the ten equatorial differences, and the coincidence with the stored 20-point set up to translation are all checked exactly from the original geometry by `minkowski_ten_cap.py`. This construction needs no nonnegative factorization, literature conjecture, or nonlinear optimizer. It is the extremal ray construction below in simpler physical coordinates.

## An independently checkable counterexample to the indecomposability assertion

The file `minkowski_twenty_points.json` contains just the 20 points, expressed by integer pairs (a,b) representing a+bφ, φ=(1+√5)/2. Set A to their convex hull. In the coordinates used here V(P) consists of the six axial points obtained by cyclic coordinate permutations of (±2φ,0,0), and the 24 cyclic coordinate permutations of (±1,±φ,±(1+φ)) with independent signs. For any convex polytopes A,B, A+B is the convex hull of all pairwise sums of their vertices. Hence it suffices to check two facts:

1. Every one of the 400 pairwise differences of the listed points satisfies the 32 facet inequalities of P.
2. Every one of the 30 vertices of P occurs among those differences.

Both hold exactly in Q(√5). Thus equality is two-sided, not just an approximation, inclusion, or common combinatorial type. Since A has at most 20 vertices and a nonzero homothet of P has 30, this already proves genuine Minkowski decomposability. Exhausting supporting planes of A additionally gives exactly 20 exposed vertices and 27 facets (20 triangles, five quadrilaterals and two pentagons). `minkowski_extreme.py` reconstructs the data without using its stored point list. A second certificate using 30-point full-dimensional summands is in `minkowski_nonhomothetic.json`; the independent `audit_minkowski_from_icosahedron.py` builds P instead as the convex hull of icosahedron edge midpoints and checks all mixed sums.

[Ardila, Castillo, Eur and Postnikov, *Coxeter submodular functions and deformations of Coxeter permutahedra*, Adv. Math. 365 (2020)](https://doi.org/10.1016/j.aim.2020.107039), Remark 8.6 and the caption of Figure 5, assert that this same H₃ fundamental weight polytope is indecomposable, and that its nef cone modulo translations is one-dimensional. The displayed example contradicts that specific H₃ assertion under their Definition 8.1. Their Theorem 8.4 is explicitly crystallographic; H₃ is not covered by it. No claim about the H₄ sentence or about the publication history of possible corrections is made here.

## Why the golden-ratio conjugation gives a summand

For a Minkowski decomposition (or, after scaling, weak summand) P=A+B each vertex v of P uniquely decomposes into its vertices a_v+b_v, exposed by a normal in the interior of N_P(v). A face of a Minkowski sum exposed by a given functional is the sum of the corresponding exposed faces. Hence for each directed edge uv of P there is a scalar λ_e≥0 with a_v−a_u=λ_e(v−u). In an ordinary decomposition of P one also has λ_e≤1. The edge vectors of a nondegenerate triangle have only the single linear dependence given by its boundary circuit. Thus its three λ's agree. Every edge of P belongs to exactly one triangle; call the resulting 20 quantities λ_t.

Write n_t for the outward normal of triangular face t normalized so that the support plane is ⟨n_t,x⟩=1. These 20 normals are vertices of a regular dodecahedron; the five triangles neighboring each pentagonal face of P correspond to one pentagon of the abstract dodecahedron. All coordinates n_t lie in Q(φ). Put q_t=σ(n_t), coordinatewise, where σ(φ)=1−φ. For a fixed pentagon of P let e_j be its cyclically oriented edge vectors, t_j their adjacent triangles, j mod 5.

The vectors e_j have only frequencies ±1 in Z/5, because the pentagon is regular. The sequence n_{t_j} is a fivefold rotation orbit, so its coordinate functions have only frequencies 0,±1. Equivalently each obeys the cyclic shift recurrence (E−1)(E²−(φ−1)E+1). All its coefficients and all entries belong to Q(φ), so applying σ gives a recurrence with roots 1 and exp(±4πi/5) for q_{t_j}. Its frequencies are therefore 0,±2. For any real scalar a and vector b∈R³ the five-term sum

```
sum_j (a+⟨b,q_{t_j}⟩) e_j = 0
```
follows because none of the sums of frequencies ±1 and 0,±2 is zero modulo 5. This is why the ordinary physical normals themselves are the wrong choice, whereas their Galois conjugates work.

Conversely, the local condition sum λ_{t_j} e_j=0 has real dimension three because the edge vectors span the pentagon plane. The five q_{t_j} are coplanar and have affine span exactly two: coplanarity and noncollinearity hold before conjugation and are determined by polynomial minors. Affine functions restricted to these five points therefore give a three-dimensional subspace, already shown to satisfy the local condition. They give all of it.

It remains to match the affine functions from the twelve faces. A simple propagation proves that *one and the same* affine function works globally: choose vertex t of the abstract dodecahedron and its three neighboring vertices. Their four q's are affinely independent; the determinant before conjugation is nonzero because the three original edge directions at a vertex of the regular dodecahedron are linearly independent, and σ preserves nonvanishing. Fit the unique affine function L on R³ to the four values. On every face adjacent to t, the known triple of noncollinear points forces the entire face values to equal L. Across an edge to a neighboring vertex u, the two faces sharing that edge already supply u and all three of its neighbors. The same reasoning supplies its third face. Connectedness propagates L everywhere. Hence all summands satisfy exactly the four-parameter linear form
```
λ_t = a + ⟨b,q_t⟩.
```
Weights determine the summand up to translation by integrating the directed edges on the connected graph.

## Sufficiency, the extremal rays, and the optimal size 20

The twenty conjugate q_t have as their convex hull a dodecahedron with twelve pentagonal supporting facets. This also has a short exact replay: for each triple form its plane, use all point signs to retain supporting planes, and check the twelve distinct five-point sets (`minkowski_conjugate.py`). They are antipodally paired. The cone of affine functions nonnegative at all these points is the cone over the polar dodecahedron (thus over an icosahedron). Its twelve extreme rays are w_t=h−⟨N,q_t⟩, one per supporting facet ⟨N,q⟩=h with h>0. Normalize by 2h. The resulting edge weights are exactly {0, 2−φ, φ−1, 1}, each on five of the triangles.

For each of the twelve extreme rays integrate a_v−a_u=w_t(v−u)/(2h), starting at a fixed vertex. All path equalities are automatically consistent because of the face closures just proved on a spherical cell complex. Direct verification `minkowski_cone.py` checks all twelve cases: exactly 20 distinct points result, a_v−a_{−v}=v, and all differences lie in P. Thus each extreme ray is represented by an actual weak Minkowski summand. The cone of such summands is closed under nonnegative linear combinations (add the complements after scaling). Consequently the whole four-dimensional nonnegative-affine cone is realized. For any summand with weights a+⟨b,q_t⟩, those of −A are the opposite weights a−⟨b,q_t⟩; their sum is constant 2a. Hence **every** nonpoint weak summand satisfies A−A=2aP, with no translation because both sides are centered. Modulo translations the choices with A−A=P are exactly the section a=1/2 of this cone; up to similarity of the q_t it is an icosahedron.

More precisely, the zero set of a nonzero nonnegative affine function on the q_t is either empty or the vertex set of an exposed face of their convex hull. It consequently contains 0,1,2 or 5 vertices. Along exactly those triangular groups the three edge scales vanish. Vertices of P mapping to a single vertex a of A form a connected component of zero edges: the corresponding chambers of the normal fan of P subdivide the convex normal cone of a, and two generic interior normals in that cone can be joined by a path crossing only a sequence of codimension-one walls in its interior. Conversely a path of zero edges clearly keeps the image vertex fixed. Contracting the three edges of a triangle decreases the number of components by at most two. Therefore a nonpoint weak summand has at least 30−2·5=20 vertices. The extreme rays realize equality. Exact counting of the four possible strata gives respectively 30,28,26,20 vertices, with 1,20,30,12 choices of the zero set. Thus the 20-point difference-body certificate is optimal. Since the twelve extreme ray constructions form a single H₃ orbit, up to translation and the physical symmetry of P the optimal shape is unique (the whole optimization still allows all asymmetric summands).

## A separate audit in the paper's own coordinates

`minkowski_coxeter.py` starts solely from the symmetric H₃ Cartan matrix with diagonal 2 and successive off-diagonal entries −φ,−1. In fundamental-weight coordinates the reflection is s_i(x)=x−x_i α_i, where α_i is column i of that matrix. Enumerating the 120 group elements gives 62 weight rays in orbits of sizes 20,30,12 (the middle orbit is unchanged if the diagram is reversed). For the middle fundamental-weight orbit the non-middle local wall inequalities (12) are tight; there are 30 distinct ones of each endpoint type. The resulting 60×62 matrix has exact rank 55, hence nullity seven. Three dimensions are translations, leaving four, not one. Two independent finite-prime specializations give rank 55 from below, and the saved seven Q(φ) kernel vectors with an identity submatrix give the complementary upper bound. This reproduces the dimension without any edge-scaling or Minkowski point data. It does not identify a cause for the discrepancy in the published calculation.

## Replays

```sh
python ico_astra/minkowski_extreme.py
python ico_astra/minkowski_cone.py
python ico_astra/minkowski_conjugate.py
python ico_astra/minkowski_coxeter.py
python ico_astra/audit_minkowski_from_icosahedron.py
```

## Minimum volume for this particular polyhedral norm

For the norm whose unit ball is P, constant width one amounts to K−K=P: the width in direction u is (h_K(u)+h_K(−u))/h_P(u). This is the standard Minkowskian width convention; compare [Averkov, *On the inequality for volume and Minkowskian thickness*](https://doi.org/10.4153/CMB-2006-019-4), pp. 185–186. His different optimization over all bodies of *minimum* width one is not being claimed here. Any convex body K satisfying K−K=P is polyhedral, because K is a Minkowski summand of P: on each cone where h_P is linear, the summands h_K(u) and h_K(−u) are convex, so must each be linear there.

Modulo translations all such bodies form the icosahedral section a=1/2 found above. Convex combinations of its parameter points correspond to Minkowski convex combinations of the bodies. By Brunn–Minkowski, the cube root of volume is concave and strictly so along a segment joining bodies that are not homothetic. Equal difference bodies preclude nontrivial dilations, and translations have already been quotiented. All 12 parameter vertices have congruent bodies (verified by the transitive H₃ action on the 12 exposed pentagonal zero sets). Hence precisely their 20-vertex shapes minimize volume. `minkowski_volume.py` triangulates all facets over an interior point using exact arithmetic and gives
```
Vol(P)=(180+68√5)/3,   Vol(A_min)=(75−17√5)/3,
min Vol(K)/Vol(P)=(241−102√5)/116 ≈ 0.111388502543288.
```
The unique maximizer modulo translation is P/2, with ratio 1/8. These are results for the specified non-Euclidean norm only, not a solution of the Euclidean three-dimensional Blaschke–Lebesgue problem. No claim of first publication of this specialization is made.
