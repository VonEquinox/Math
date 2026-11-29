# Six-dimensional outer sections: all arrangements on at most four projective quotient lines

Let the three-dimensional target be the regular icosidodecahedron P (30 vertices) or its polar P° (32 vertices). Suppose it is a linear section of a six-dimensional bounded outer polytope Q with ≤11 vertices. Then exactly eleven are needed. The rank-three quotient vectors b_i of its outer vertices need **at least five distinct nonzero projective lines for P**. The scope and the final polar verdict are recorded below. No unrestricted extension complexity of twelve is concluded.

## Small quotient arrangements, with no symmetry, equal-length, or generic perturbation assumption

The section is the image of the barycentric simplex slice L in NONUNIFORM_GALE.md. Its vertices correspond to minimal positive dependences among the b_i; choose one actual, strictly positive support per true target vertex. Every slot must be used, because otherwise the slack matrix would have nonnegative rank ≤10. At most one b_i can vanish, and if present it must be selected in its singleton code, by the certified rank-ten minors surviving any three signed deletions. Two different labels must occur in ≥4 selected target vertices jointly (SPARSE_GALE.md). These statements apply unchanged in codimension three.

If the nonzero b_i occupy at most three projective lines spanning rank three, all nontrivial circuits are antipodal pairs on one line. There are at most 14 circuits (even ignoring label usefulness gives at most 20). For four projective lines with a coplanar triple, there is at most one such triple because the lines are distinct and span rank three. Positive circuits are opposite pairs and the cyclically consistent three-line positive triples; the outside fourth line must have both signs for all its slots to occur. Their largest possible circuit count is 28. Thus neither case can produce 30/32 distinct target vertices.

In the remaining case four projective lines in RP² form a projective frame. Choose representatives B₁,…,B₄ directed so their unique linear dependence has all positive coefficients a_g. Write b_i=ε_i t_i B_{g(i)}, t_i>0. Let p_g,m_g be the multiplicities of ε=+,−. Apart from z=0 or 1 zero singletons, the minimal positive circuits are all opposite pairs in one group, all positive signed choices of one slot in each of the four groups, and all negative such choices. Thus

```
N=z + ∑ p_g m_g + ∏ p_g + ∏ m_g,    z + ∑(p_g+m_g)=11.
```

Group permutations and simultaneous sign inversion are relabelings, not symmetries imposed on Q. Enumerating all nonnegative integer count patterns, retaining only those using every slot and meeting the necessary pair-use count, gives fourteen candidate dictionaries for P and eleven for P°. The unrestricted maximum N here is 54. In decreasing N the three largest pure patterns have multiplicities (2,3,3,3), (2,2,3,4), and (2,2,2,5) with N=54,48,40. Importantly the census also includes mixed orientations and the one-zero cases.

**Independently verified completeness.** `gale_rankthree_fourlines.py` classifies multiplicities and explicitly writes every signed eleven-slot circuit. `verify_low6_types.py` instead enumerates all ordered eight-direction count vectors, computes all primitive positive dependence supports of fixed integer line representatives by exact rational nullspace elimination, and counts/rebuilds the support dictionaries before taking symmetry. They give the same fourteen and eleven *keyed* dictionaries, and verify maxima, with all slots usable, of 14,28,54 in the three arrangement modes. A frame of four projective points has no geometric parameter beyond an invertible 3×3 change of quotient coordinates, reorientations, and positive per-slot magnitudes. The proof below keeps those magnitudes arbitrary.

## The linearization that makes the 6D family tractable

Set ℓ_i=a_{g(i)}/t_i for each nonzero slot; for a zero slot choose any ℓ_i>0. Every positive circuit C, including an opposite pair, now has unnormalized barycentric coefficients **exactly ℓ_i on C** and zero elsewhere: for an antipodal pair its two signed contributions cancel; for a four-circuit the common sign multiplies the original positive relation. Consequently with x_i the spatial parts of the outer points in a splitting H⊕quotient and Y_i=ℓ_i x_i,

```
 p_C = (∑_{i∈C}Y_i)/(∑_{i∈C}ℓ_i).
```

This is not an assertion that the true L or Q is an affine product or that different slots on the same ray have the same length. It exhibits L as a positive projective rescaling of the 0/1 circuit columns a_C. For a **fixed map** of chosen distinct codes to all target vertices, feasibility here reduces to real linear feasibility: enforce ∑_{i∈C}Y_i=p_C∑_{i∈C}ℓ_i on each chosen code, ℓ_i≥1 after common scaling, and every target facet inequality α·∑_{i∈D}Y_i≤h∑_{i∈D}ℓ_i for *every* circuit D, chosen or not. Conversely take q_i=(Y_i/ℓ_i,ε_i a_{g(i)}B_{g(i)}/ℓ_i), setting b_i=0 on zero slots; then its convex hull has the required section, since the slice projects to the convex hull of all normalized positive circuits. It has at most eleven actual vertices and dimension ≤6; earlier lower bounds and a separately specified affine-dimension check can distinguish a particular exact-size/type requirement. For the present exclusion only necessity is needed.

A balanced four-trade a_C+a_D=a_E+a_F between four distinct 0/1 codes forces the target segments p_Cp_D and p_Ep_F to meet in their *relative interiors*, by using the positive coefficients ∑ℓ_i from the displayed expression. This can involve three or all four different changing level-groups, beyond an ordinary square face of L. An exhaustive table compares bitwise unions and intersections (determining a 0/1 pair's integral sum). For the largest dictionary there are 1,809 distinct balanced four-trades, versus 243 quadrilaterals from individual source two-faces. There are additionally 114,768 disjoint balanced three-vs-three trades in that dictionary; the reported four-trade proof does not pretend to impose them all.

For any partial assignment let A be its 0/1 circuit-column matrix of rank d. A homogeneous linear map Y should carry each a_C to a positive multiple of (p_C,1). Write the three linear equations per chosen code in the entries of the four rows of Y. Their common coefficient matrix E has rank ≤4d because all equations use row directions from span(A). If rank(E)=4d, every compatible Y kills the whole span, contradicting positive last coordinate. A lower-rank certificate modulo 65,521 (φ→6009) proves the required full real rank, since all denominators are units at that good prime. The rank d of a 0/1 submatrix is computed exactly by the same prime: here its rank ≤8, each of its columns has norm ≤2, and every nonzero integer maximal minor has magnitude ≤2⁸<65,521. The complete circuit column span has dimension eight (the positive null cone of a rank-three matrix spans its kernel; all slots are used, giving a strictly positive feasible vector). Eight independent original coordinate rows provide a simultaneous faithful coordinate reduction of this span. The rank of the stacked system is checked incrementally with backtracking; a rank drop mod p can only miss a true exclusion, not create one.

`verify_gale_modular_example.py` replays two small examples in the *uncompressed* 44 homogeneous variables over Q(φ) itself, independently of the modular C++ search. On 11 selected vertices of P one gets d=8, rank(E)=32. On nine selected vertices of P° one gets d=6, rank(E)=24. This is a strict linear contradiction, not failed numerical fitting.

## Enumeration and positive control

The search additionally uses the target's actual edge/facet pullback rule, coplanarity and cyclic order of genuine two-faces of L, multicomponent private lower quotas, and six-cycle Radon requirements with two shared quotient slots, all as proved in NONUNIFORM_GALE.md. In contrast to the 5D planar search, *no three-slot/five-dimensional concurrency assumption is used*. On the four-general-line inputs, rank of a union of whole circuits is three when a four-circuit is present; otherwise it is min(3, number of antipodal-pair line classes) after removing zero slots. This is enough to reconstruct the cyclic order of every source two-face, including polygons with six vertices. All automorphisms used preserve the whole actual circuit dictionary. The two actual target vertex orbits are both tested on the polar side; the single target orbit suffices for P. The P campaign with four basic lines is complete, including a 4,360,866-node rejection of the 54-circuit case without even needing the modular predicate.

A real 6D positive control has quotient e₁,e₂,e₃,−e₁−e₂−e₃ with group multiplicities 3,6,1,1. Two spatial polygonal groups give the targets (i,i²+j²,j), all exposed individually by the functional (2i,−1,2j). Every circuit image is genuine. All current exact tests, including balanced trades, modular rank, and virtual image faces, accept this real 18-vertex example. No CAD/SMT timeout is counted as a rejection.

```
python3 ico_astra/gale_rankthree_fourlines.py
python3 ico_astra/verify_low6_types.py
python3 ico_astra/gale_low6_control.py
python3 ico_astra/gale_mod_vertices.py
python3 ico_astra/verify_gale_modular_example.py
g++ -std=c++17 -O3 ico_astra/gale_trade6.cpp -o /tmp/ico_gtrade6
/tmp/ico_gtrade6 25000000 6 </tmp/ico_fourl30.dat
```

The ordinary 5D census and projective six-cycle machinery are documented separately (NONUNIFORM_GALE.md, PROJECTIVE_PENCILS.md). Neither the 6D quotient-line bound nor any auxiliary Minkowski decomposition is a solution of the unrestricted 11-versus-12 problem.

**Final polar result.** The 54-code polar frame also closes, in 2,227,986 nodes (gale_fiber6_big32.log). Thus both P and P° need at least five nonzero projective quotient lines in dimension six. The stronger binary exclusion, including all 5/6-line real configurations binary over F₂, is proved in BINARY_QUOTIENT.md.
