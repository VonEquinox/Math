# A binary quotient cannot realize an eleven-vertex 5D or 6D outer section on either shore

Let P be the regular icosidodecahedron and Z=P° its polar. In any representation of P **or** Z as a three-flat section of a bounded 5- or 6-polytope with at most eleven vertices, its actual quotient vector configuration b_i has a **nonbinary** underlying matroid. In particular it cannot have a totally unimodular quotient representation up to projective coordinate change, nonzero slot scalings, parallel/antiparallel multiplicity, and zero slots. A matroid is binary if the linear independence pattern of its specified columns is representable over the field of two elements. We do not assume an otherwise symmetric lifting, distinct quotient points, or a fixed arrangement of magnitudes. Nonbinary does not mean that a realization has a free projective parameter; some nonbinary matroids are rigid.

**What this does not prove.** Unrestricted rank and extension complexity are still 11 or 12. For any width-eleven factorization the two-sided rank inequality ensures at least one side has a 5D or 6D lift (4D was separately excluded), and polarity turns it into one of the outer sections just considered. On that low-dimensional shore, the quotient cannot be binary. This statement does not assert that every higher-dimensional presentation automatically has a nonbinary quotient.

## 1. Reduction from binary linear algebra

Parallel and opposite nonzero quotient vectors define the same element after simplification; zero slots are loops. In rank two (5D outer polytope) a binary simplification has at most the three nonzero vectors of F₂². Two or fewer projective lines give at most 21 positive circuits under full label use, hence cannot produce 30 or 32 distinct target vertices. With three projective lines, choose oriented real representatives B_g so ∑a_g B_g=0 for a_g>0. Write each actual quotient b_i=ε_i t_i B_g, t_i>0. The minimal positive circuits, besides zero singletons, are opposite pairs and one slot from each of the three groups, all signs simultaneously + or simultaneously −. All are covered by the fixed normalization ℓ_i=a_g/t_i. Complete signed counts give 23 eligible dictionaries for P and 16 for Z, up to harmless relabelings.

In rank three (6D outer), first consider at most four projective lines; these are treated **regardless of binarity**. At most three independent lines give at most 14 useful positive circuits; when three of four lines are coplanar the maximum is 28. Four general lines are a projective frame with the identical positive normalization; their census has 14/11 candidate dictionaries on the two shores. See SIX_DIMENSIONAL.md for full details.

It remains to understand all real rank-three binary configurations on ≥5 different projective lines. The seven possible projective points over F₂ form the Fano matroid. Their entire incidence pattern has no real realization: choose real basis representatives e₁,e₂,e₃; by rescaling they may be taken standard and the three collinear `ij` points can be taken `e₁−e₂,e₁−e₃,e₂−e₃` (the collinearity gives the third normalization once the first two are fixed). The seventh real direction would lie in the three spans `⟨e₁,e₂−e₃⟩`, `⟨e₂,e₁−e₃⟩`, `⟨e₃,e₁−e₂⟩`. For its coordinates this says y=−z, x=−z, x=−y, impossible for a nonzero vector in characteristic zero. Therefore ≤6 projective points are possible.

Choose a binary coordinate change sending a missing point to (1,1,1). The remaining six binary directions are the edge incidence vectors of K₄, after deleting one row of its binary incidence matrix (three basis directions e_i and their three pair sums). Five or six points thus have the unlabeled matroid of K₄ minus one edge, or of all K₄. There is no hidden real projective moduli assumption: choose a star of three edges at a graph vertex of full degree. It supplies an independent real basis. Each other edge ij lies in the span of its two star endpoints and is different from either. For K₄−e there are just two such edges; their two nonzero ratios are absorbed by rescaling the three basis vectors so both become differences of the corresponding basis vectors. For K₄ the third nonstar edge belongs to the dependent triangle of the three nonstar edges, forcing exactly the coherent third difference. Thus each actual real vector is a positive multiple of one **directed edge** of a single projectively transformed tetrahedron. This derivation does not invoke a high-rank matroid decomposition theorem.

## 2. Signed four-node directed graphic census

Use slots on oriented tetrahedron edges u→v. A set of the corresponding incidence vectors has a minimal positive dependence exactly when it is a directed simple cycle: opposite arcs on one edge give a length-two cycle; length-three and -four cycles are also possible. Indeed a nonnegative circulation decomposes by following edges to the first repeated node and subtracting the least cycle flow. Minimal support therefore consists only of one directed cycle and the primitive dependence has all coefficients one. If the original slot vector is t_i times that directed edge, choose ℓ_i=1/t_i. Opposite copies may have independent positive lengths. Then every actual positive code has the same diagonal slot normalization as in the frame cases.

The twelve directed types have 6 length-two, 8 length-three and 6 length-four primitive types. For ordered multiplicities m₁,…,m₁₂ and 0 or 1 zero slot, their lifted positive-circuit count is

```
N=z + ∑_{primitive directed cycles C} ∏_{j∈C}m_j.
```

Every true slot must be used, or a width-ten factorization results, and each pair of distinct labels occurs in at least four selected targets jointly by the proven 10-minor survival. These are necessary, never sufficient. Permuting the four graph nodes or reversing every arc is relabeling, not an assumption on the numerical target map. With ≥5 different unoriented directions a five-edge support has maximum N=45, a six-edge support maximum N=36. The full eligible set consists of **57** dictionaries for P, **30** for Z, including all signs, repeated/opposed rays and the case of a possible loop. `gale_graphic6_catalog.cpp` computes the cycles combinatorially; `verify_graphic6_types.py` instead uses exact rational Gaussian elimination on actual integer direction vectors to identify all primitive circuits, loops over unoriented multiplicity orbits, then verifies the complete list by key and N. The two constructions independently agree.

## 3. Universal projective normalization and tests

For each of the cases above the same positive ℓ_i normalizes *every* minimal positive circuit to its 0/1 support vector. If a_C is that indicator and p_C its target position, a single homogeneous linear map Y satisfies

```
Y a_C = (∑_{i∈C}ℓ_i)(p_C,1).
```

For a fixed discrete assignment, imposing the target equations for selected codes, ℓ_i>0 (equivalently ℓ_i≥1 after a common normalization), and all target facet inequalities for **all** omitted circuit images is an ordinary linear feasibility problem. The backtrack need not solve every LP: it exhausts all assignments by only necessary conditions, including true pullback-face containment, exact crossings of four balanced code trades, projected six-cycle Radon constraints, exact multicomponent capacity quotas on private cells, and rigorous field-rank cuts. An exhaustive NONE on this relaxation suffices. See SIX_DIMENSIONAL.md, NONUNIFORM_GALE.md and their replay scripts for the mathematical derivations. The full campaign used separate rank tables for graphical cases: on a label set the quotient rank is the number of successful merges of the four endpoints, including isolated graph nodes.

**Omitted-code inference.** For a target face F, take U_F to be the union of the supports of all currently known source circuits mapping into F. Every complete-dictionary circuit supported in U_F, even one never selected to represent a vertex, maps into F. This follows since the mean of the known on-F lifts lies in the relative interior of the source coordinate face on U_F and in the pulled-back exposed face. Accumulate the target-face intersections for *each* circuit: an empty intersection is a real contradiction, even for an omitted code. If an intersection G is contained in another target face F′, the entire circuit must also be included in U_F′, and these implications can be iterated. At most |V(F)|+N−n complete codes can be forced into F, because only N−n can be omitted and only |V(F)| distinct assigned originals lie in F. Coincident images in G are allowed; circuits not selected are never falsely required to be distinct or to hit target vertices. Synthetic controls with genuinely omitted circuits test the distinction.

## 4. Exact outcome and independent controls

| Target | 5D three-line dictionaries | 6D four-line frame dictionaries | 6D additional K₄ or K₄−e dictionaries |
|---|---:|---:|---:|
| P, 30 vertices | 23/23 excluded | 14/14 excluded | 57/57 excluded |
| Z, 32 vertices | 16/16 excluded | 11/11 excluded | 30/30 excluded |

The large P frame has an independent four-trade search completing in 4,360,866 nodes without using the projective matrix rank test; its independent modular version also closes. The large polar frame closes in 2,227,986 exact searches' nodes with the omitted-fiber logic. The 44-variable worked examples in `verify_gale_modular_example.py` directly recompute exact Q(φ) ranks as well as the modular versions. The geometric 5D controls use 25/25,20/21 and19/21 true target/available circuit vertices, hence zero/one/two omitted codes. The six-dimensional 18-vertex actual projective-frame control and its independently relabeled graphic four-cycle control also return FOUND.

After generating the common planar and domain files as in NONUNIFORM_GALE.md and SIX_DIMENSIONAL.md, replay or check the keyed coverage:

```
python3 ico_astra/gale_ranktwo_threelines.py
python3 ico_astra/gale_rankthree_fourlines.py
g++ -std=c++17 -O3 ico_astra/gale_graphic6_catalog.cpp -o /tmp/ico_ggraphiccat
for n in 30 32; do /tmp/ico_ggraphiccat $n /tmp/ico_graph6_${n}.list; done
python3 ico_astra/gale_graphic6_data.py
python3 ico_astra/verify_binary_quotient.py
```

The last check regenerates/compares the independent signed counts and scans the matching CSP replay logs; every expected dictionary must have an exhaustive verdict and none can have FOUND. Full search engines: `gale_frame5.cpp`, `gale_fiber6.cpp`, `gale_graphic6.cpp`; compile with `g++ -std=c++17 -O3` and feed the corresponding `ico_threel…`, `ico_fourl…`, `ico_graph6_…` files on stdin, with arguments `30000000 8`. OPEN is never an exclusion, and the independent control runs use different targets.
