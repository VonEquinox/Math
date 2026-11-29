# Unrestricted planar-quotient census and two new obstructions

**Scope.** Suppose the 30-vertex regular icosidodecahedron P, or its 32-vertex polar, is a section of a 5-dimensional bounded outer polytope with at most eleven vertices. Polarity relates precisely this model to a 5-dimensional, at-most-eleven-facet extension on the opposite shore. The unrestricted xc is NOT determined: the public interval remains [11,12]. This is a necessary reduction in an asymmetric, possibly nonuniform class. It does not transfer indiscriminately to dimension six.

## All signed planar orders, including zero and antipodal classes

The 11-vertex assumption is tight (a smaller outer polytope would imply ordinary extension complexity ≤10). Quotient by the three-flat of the section; for the eleven outer vertices q_i let b_i be the two quotient coordinates. The preprojection barycentric polytope

```
L={ x≥0 : 1ᵀx=1, ∑_i x_i b_i=0 }
```

has vertex supports exactly the minimal positive circuits of the b_i. Each distinct target vertex can be assigned one distinct such code, with geometrically forced positive coefficients. Moreover every label is used in some chosen code: otherwise the slack factorization from the coordinate inequalities of L has width at most ten. A zero b_i occurs only in the singleton circuit {i}; there can be at most one zero label, by the unconditional ten-minor survival proof in SPARSE_GALE.md. A present zero singleton therefore cannot be omitted. The chosen codes are actual positive supports, never just maximal allowed rectangles.

To enumerate all possible quotient dictionaries, cyclically order the distinct projective lines in RP¹ and choose a half-circle. On line i specify p_i points on its positive representative and m_i on its negative. Sum(p_i+m_i)=11−z. A minimal positive pair consists of points of opposite sign on one line. A minimal positive triple uses three distinct lines; in increasing projective order its endpoint signs agree and differ from its middle sign. These conditions are immediate from the signs of its three ordered minors. They remain exact with all within-ray copies, with opposite rays and with a possible zero. Rank one is a separate class, already excluded as a four-dimensional outer section. Finite canonicalization doubles the ordered word by appending its sign-swapped copy and takes its least cyclic orientation allowing reversal; this is a harmless quotient by relabeling, not a symmetry imposed on the representation. Raw lists have 443,520 (z=0) and 129,904 (z=1) decorated compositions. After canonicalization respectively 17,091 and 5,633 rank-two types remain before the positive-span/vertex-count conditions.

Consecutive same-sign *pure* symbols may be merged without changing the hypergraph of positive circuits: their two slots cannot meet in a positive triple unless a middle slot of opposite sign intervenes; all their pair incidences are empty; replacing the two positions by one equal-sign multiplicity preserves positive triples using only one of them. Apply also across the cyclic cut. This compression **does not** assert that the physical b's have become collinear. Accordingly the concurrency code recognizes quotient-independent pairs only when a true positive triple witnesses them, or their distinct line classes both contain a positive pair. For a union of whole positive circuits, its exact quotient rank is 2 if a positive triple occurs; otherwise all its nonzero slots are in antipodal pairs and the rank equals min(2, the number of antipodal-pair linkage components). No geometric rank of arbitrary unrepresented pure slots is inferred from compression.

Enforcing enough circuits and that every pair of labels be used by at least four chosen vertices (SPARSE_GALE.md) leaves 11,297 canonical projective types / 1,611 condensed dictionaries for P; 9,830 / 1,342 for its polar. The pair condition is redundant in counting the survivors in these two instances, though its proof is independent.

## Verified near-saturation exclusion

When N=|V(L)| there must be at least n target vertices, but N can be larger because some images may be interior, duplicate or otherwise unselected. The exact direct backtrack gives the following results. The number of dictionaries and the number of pre-compression projective types corresponding to them are in parentheses:

| target | N=n | N=n+1 | N=n+2 | N=n+3 |
|---|---:|---:|---:|---:|
| P, n=30 | 122 (560) | 147 (907) | 105 (536) | 157 (956) |
| P°, n=32 | 105 (536) | 157 (956) | 110 (593) | 118 (619) |

**Every entry is excluded.** Thus any such 5D outer representation must have at least 34/36 respective vertices in L *before projection*. The putative outer polytope still has eleven vertices. The result does not rule out the many higher-surplus dictionaries, nor a 6D lift. For n,n+1 a separate explicit retained-code mapping implementation excludes 1,899/1,998 retained dictionaries, including all allowed omittable circuits, independently of the direct surplus propagation. For n+2 the initial exact completion uses the direct CSP plus deep replays for its 45/61 unresolved (or prior lower N deferred) instances. For N=n+3 the (less restricted) initial screening was followed by a complete cyclic-geometry replay with short final deep rechecks; `verify_gale_cut_logs.py 3` compares every log with regenerated census keys, rejects any unclassified case, checks raw multiplicities, and verifies the separate 1,899/1,998 low-surplus runs.

For a target face (including edges) union all codes of the targets selected in that face. Every chosen circuit outside that face must not be contained in this union, because the average of the inner chosen barycentric points lies in the relative interior of the corresponding source coordinate face. A linear exposed face of L containing this average contains that coordinate face. Further, any four chosen target points carried by a subset U on which L_U has dimension ≤2 must be coplanar. Source dimension for a union of feasible circuits is |U|−rank{b_i:i∈U}−1. These tests are applied both to P and P°. Source automorphisms are only used after checking the *whole* positive-circuit hypergraph, and pointwise stabilizing the already assigned circuits. Force the first selected code to one representative of the actual target vertex orbit (one orbit P, both orbits P°). The code only skips the zero singleton if it is impossible by the independent width condition above.

```
# Common geometry setup; Python modules in ico_astra find ico_mining automatically.
python3 ico_astra/section_grid_data.py
python3 ico_astra/polar_grid_data.py
for n in 30 32; do python3 ico_astra/gale_general_data.py $n; python3 ico_astra/gale_chords.py $n; done
g++ -O3 -std=c++17 ico_astra/gale_degenerate_catalog.cpp -o /tmp/ico_galedegen
g++ -O3 -std=c++17 ico_astra/gale_general.cpp -o /tmp/ico_galec
g++ -O3 -std=c++17 ico_astra/gale_map.cpp -o /tmp/ico_gale_explicit
for n in 30 32; do
 /tmp/ico_galedegen $n /tmp/ico_degen$n.list
 python3 ico_astra/gale_degen_reduce.py $n
 python3 ico_astra/gale_degen_data.py $n 3 /tmp/ico_gald$n.dat
 python3 ico_astra/gale_degen_selected.py $n
 /tmp/ico_gale_explicit 3000000 < /tmp/ico_gelexplicit$n.dat
 # A clean one-stage deep replay through N=n+2 (no previous exclusion logs needed):
 python3 ico_astra/gale_degen_data.py $n 2 /tmp/ico_gald${n}_cut.dat
 /tmp/ico_galec 1600000 2 < /tmp/ico_gald${n}_cut.dat
 done
```

## Exact cycling geometry, valid on any true three-dimensional target

A genuine two-face of L has cyclically ordered vertices. If four distinct target vertices arise from four such vertices, the affine map on this face has rank two (four vertices of a convex polytope cannot lie in one affine line); hence it is injective there, and respects the cyclic order. In particular, not just arbitrary coplanarity but the *specific pair of crossing diagonals* is preserved. One can recover the source cycle exactly from the circuit dictionary: two vertices of L_U are adjacent precisely when the union of their supports generates a one-dimensional face. The exact target crossing table has 2,235/2,340 strict interior chord intersections for P/P°. This also works for two-faces in cuts of higher codimension, when their circuits are recorded correctly. For a rank-two three-slot T and a four-slot F supporting two target vertices as in PROJECTIVE_PENCILS.md, all four outer homogeneous points are independent (rank 2 of quotient plus the two independent kernel points). Thus X_T lies on their target chord segment **if and only if** T contains a positive circuit: if not, the omitted coordinate is positive at both endpoints and on their entire segment, whereas it vanishes at X_T. This extra sign is often redundant with preserving the full polygonal cyclic order, not counted twice.

**Longer cycles survive without four-cycles.** Fix any nonzero b_k. Work with the homogeneous ambient space and quotient by the line through the homogeneous outer point q_k. This leaves H=ker β, the four-dimensional homogeneous target space, embedded injectively as a codimension-one subspace in the resulting five-space. The surviving transverse linear functional γ can be taken as γ(\bar q_i)=det(b_k,b_i). A positive triple {k,i,j} has γ_iγ_j<0, thus gives an edge ij between the two sides. The points X_i=\bar q_i/γ_i live in the common affine hyperplane γ=1. For every such edge orient from γ_i>0 to γ_j<0. Positive barycentric coefficients of the associated target vertex p_e imply

```
X_i−X_j = λ_e (p_e,1),       λ_e>0.
```

Indeed the coefficients on q_i,q_j, respectively 1/γ_i and −1/γ_j, are positive and are proportional to the two coefficients in the genuine circuit; the difference is in H, and projection kills q_k. Thus around *every* simple even cycle, alternating positive multiples of its target homogeneous points cancel. Taking the last coordinate and normalizing shows that the convex hulls of the two alternating point sets intersect in their relative interiors: each convex combination uses every member with strictly positive weight. This necessity is not equivalent to merely checking coplanar quadruples. Equivalently every affine target functional orients these bipartite edges by scalar potential differences; a strict directed cycle, allowing equalities on weak edges, is forbidden.

For a six-cycle the two target triangles must have intersecting relative interiors. An exact target test enumerates both orientations of hyperplanes through target triples and rejects a weak separation of the two triples if at least one inequality is strict. This is complete: if six vertices span affine dimension 3, the cone of separating functionals in the four-dimensional space of affine functions is pointed, so a nonzero extreme ray has three independent active point constraints. If they span a plane, pass to its 3D affine-function space and use an extreme ray through two independent points; extend to a hyperplane through any third target point off that plane. Three distinct target vertices are never collinear. Gordan/separation for two polytope relative interiors establishes the claim. Counts: 1,459,140 (P), 2,336,780 (P°) unordered disjoint target triangle pairs have intersecting relative interiors. A candidate may have many cycles sharing edges, which actually require the *same* λ_e across cycles. The code currently imposes single-cycle triangle checks, a necessary relaxation.

A small source example holds k=0 and uses 3 copies on each of two other rays; e.g. b_k=(1,0), b_A=(−1,1), b_B=(0,−1). Six alternating C₆ triples admit the bitmasks (19,21,37,41,73,67). Send them cyclically to P target indices (24,6,13,9,27,22). No four chosen circuits have ≤5-slot union; all selected geometric facet/edge closure checks pass; all 44 forced-private marks have compatible pairwise determinant inequalities and the two-corner joint lower quota tests yield no contradiction. Yet the first Cartesian coordinates around this target cycle are (1,−1,φ,−1,1,−φ). The affine hyperplane x=0 separates its two alternating triples **strictly**. This eliminates even the six-point partial assignment. `gale_six_witness.py` verifies it directly. Four extra outer slots are irrelevant to the necessity on these seven and can be added without changing the selected positive circuits. No entire five-dimensional branch is claimed eliminated solely by this illustrative local witness.

## The multicomponent certificate inside the candidate codes

A partial map can force true private cells before other target vertices are chosen. For a facet f with current union B_f of assigned on-facet codes, all those labels have U_fk=0. At a positive assigned column v, if c(v)\B_f={k}, that sole label must furnish 100% of S_fv (additional incidences cannot reintroduce a label previously forced zero). Two private diagonal cells (f,i),(g,j) of k yield normalized fractions x=T_{k,fj}/S_fj, y=T_{k,gi}/S_gi satisfying

```
xy=ρ=S_fi S_gj/(S_fj S_gi),    0≤x,y≤1;   in particular x,y≥ρ.
```

If a cross entry vanishes or ρ>1 the assignment fails its usual binary check. Otherwise enter both lower quotas. For each cell sum over *different* labels, taking only the largest established quota per label. Total >1 is impossible, even if each corresponding binary check passes. The enumeration uses the conservative integers floor(8192ρ), with every rounding decision by golden-field comparison, so a rejection from their sum is exact. The independent small verifier computes the precise ratios, not floors.

Example partial P map (target: true 11-slot bitmask) 0:96, 1:160, 4:560, 6:548, 7:288, 8:38, 10:1057, 12:1072, 13:521, 20:1060. It has 75 forced marks, **zero** pair violations. But at (f4,v20), label 10's marks (4,10),(8,20) force quota φ−1; label 2's marks (4,6),(19,20) force 1/2. Thus the sum φ−1/2>1 is strict and rules out every completion. This does not mean all label supports or all 5D lifts are impossible. Independent verify: `python3 ico_astra/gale_joint_witness.py`.

**Positive controls for new cuts.** `gale_cyclic_control.py` creates three actual 5D outer polytopes. The quotient vertices are repeated at (1,0),(0,1),(−1,−1). The first two groups have spatial points on transverse coordinate parabola polygons; the last is a singleton. The section is the Minkowski sum of the two polygonal groups (up to scale). All target face signs are computed afresh. The 25/25, 20/21 and 19/21 vertex/circuit examples give genuine maps with zero, one or two omitted positive circuits. All are FOUND with the inverse retained-code CSP, the cyclic face backtrack, with private joint capacities, and with all six-cycle conditions. Use `gale_sign_planes.py`, `gale_quota_data.py`, `gale_six.cpp` and the supplied logs. These controls detect a blanket inconsistency, not proof completeness by themselves.

**Dimension-six transfer of the long-cycle lemma (not the enumeration).** In any codimension c, fix c−1 slots K with independent quotient vectors b_k. Their homogeneous outer vectors are independent, their span U_K is disjoint from H, and quotienting by U_K leaves the homogeneous target H as a hyperplane. For a positive (c+1)-circuit K∪{i,j}, the quotient's one transverse scalar γ is nonzero with opposite signs on i,j. The identical normalization of q_i and q_j yields X_i−X_j=λ_ij(p_ij,1) with strictly positive λ. Thus all cycle Radon necessities hold unchanged. In particular in a 6D outer presentation of a 3D target (c=3), fixing two shared independent slots of four-label circuits suffices. This is a universal restriction, not an exhaustive catalogue of rank-three quotient oriented matroids.

The concrete two-label overdraw above already follows from six assigned P targets only: restrict to 1:160, 6:548, 10:1057, 12:1072, 13:521, 20:1060. These six alone force all four displayed corners, have 28 forced private marks, and have zero binary violations. An exhaustive subsearch of the ten chosen records finds no 5-record subset forcing those identical four corners; this is not a claim on global minimality.

**Next complete tier on P, 13:05 UTC+8.** All 110 condensed dictionaries at N=34, representing 593 raw projective orders, are excluded as well; P now requires N≥35 in any width-eleven 5D outer section. This is not an xc=12 proof. The solver uses exact matching of complete positive-code domains (necessary all-different), the 1,080 audited 10-minor cutoffs on simultaneous label hits, and virtual face closure of omitted circuits. The original ten-minor geometry does not change: if two labels both miss a given rank-ten target minor, its width would be at most nine. At each branch the allowed row and column masks used to establish a miss are *supersets* of eventual supports; no optional cell is forced positive. See gale_full5.cpp, gale_all34_30.log, verify_gale_cut_logs.py 4 3.

**13:20 UTC+8:** the complete next tier on Z is now done too: N=36 has 106 condensed dictionaries/913 raw angular types, all excluded. The unrestricted five-dimensional preprojection minima are N≥35 on P and N≥37 on Z. See gale_verify_cut4.log. Additionally every 5D solution on either shore must use ≥5 distinct nonzero quotient directions; four actual projective lines allow an arbitrary cross-ratio, and the complete per-metric search is in FEW_PROJECTIVE_DIRECTIONS.md.
