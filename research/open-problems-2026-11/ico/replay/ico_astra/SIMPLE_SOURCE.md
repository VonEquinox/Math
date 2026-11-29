# Low-`g₂` simple barycentric sources cannot realize either shore

Let (T) be the regular icosidodecahedron or its polar. Suppose an unrestricted six-dimensional bounded polytope (Q) with at most eleven vertices has the three-dimensional section (T); all eleven vertices are necessary by the published `xc≥11`. Quotienting the ambient affine space by the section plane gives (b_i\in\mathbb R^3), up to the usual choice of an origin in that plane. The bounded barycentric source is
```
L = { x_i ≥ 0 : ∑ x_i = 1, ∑ x_i b_i = 0 },       π(L)=T.
```
Every target vertex has a lift among the vertices of L. Each such vertex of L has a unique nonempty minimal positive-dependence support (a zero singleton is allowed). Every one of the 11 slots must appear in the selected vertex lifts: unused coordinates give a 10-facet section of a simplex that still projects onto T. Averaging the selected lifts gives a strictly positive point in L. The four equations have rank 4 (the b_i span their quotient, and a strictly positive affine combination vanishes), so dim L=7. Each of the eleven coordinate inequalities defines a distinct actual facet: otherwise L would have at most ten facets and would itself be a forbidden extension of T. Simplicity is consequently equivalent to every vertex support containing exactly four slots.

**Theorem, conditional only on simplicity.** If L is simple, its simplicial polar (D) has (g_2(D)\ge3), hence (f_1(D)\ge52) of the possible 55 edges. The total number (N=f_0(L)\ge38). Neither number is yet a claim about nonsimple sources or the unrestricted extension complexity.

Let (h_j) denote the h-numbers of D. Dimension 7, 11 vertices, and Dehn–Sommerville give (h=(1,4,4+g_2,4+g_2+g_3,4+g_2+g_3,4+g_2,4,1)), hence (N=26+4g_2+2g_3). Also (g_2=f_1-7\cdot11+28=f_1-49). The g-theorem gives (g_3\ge0) and (g_2=0\Rightarrow g_3=0); the stacked case has only 26 facets.

For (g_2=1), the [Nevo–Novinsky classification](https://arxiv.org/abs/0804.1813) says that D is stacked over a free sum of two simplices of dimensions ≥2, or over the free sum of a polygon and a 5-simplex. With exactly 11 vertices, polarizing leaves twice vertex-truncated Δ₂×Δ₅ or Δ₃×Δ₄, once vertex-truncated square×Δ₅, or pentagon×Δ₅. The first cuts are equivalent by combinatorial transitivity; all second-vertex choices are explicitly retained. This is combinatorial relabeling, not an assumption that the realization, extension or projection possesses symmetry.

For (g_2=2), [Zheng, Theorem 5.3, its two proof cases, and Corollary 5.5](https://arxiv.org/pdf/1607.05757) yield the following exhaustive construction.
1. A connected sum of two (g_2=1) spheres. Vertex count 11 forces both summands to have 9 vertices. Each is ∂Δₐ*∂Δ₇₋ₐ with (a=2,3). Fix facets using combinatorial transitivity. Remaining gluings are double cosets of permutations preserving the a/b block in each facet: classified by the single intersection size. The code additionally loops over all 7! gluings when identifying the possible sizes.
2. A prime with nonstacked links everywhere has the suspension of a two-simplex-boundary join type, with dual `Δ₁×Δ₂×Δ₄` or `Δ₁×Δ₃×Δ₃`, then one stack to reach 11 vertices.
3. A prime possessing a stacked vertex link is a central retriangulation along either three adjacent facets in a stacked sphere, or two adjacent facets in a (g_2=1) sphere. Enumerate all bases up to 10 vertices. Enumerate the two- or three-facet connected sets with exactly (7+s-1) vertices (any stacked six-ball of s facets has this size); cone the boundary to the new vertex. Finally allow all ordinary stackings up to 11. Extra objects could only weaken exclusion.
4. Compute g₂, and merge only facet-incidence isomorphic descriptions using exact bijection backtracking (colour refinement is merely a bucketing optimization). There are 35 eligible 11-vertex types, split by their number of facets as (14,16,5) at (N=34,36,38), respectively. This statement needs no database of abstract oriented matroids.

For each type take actual candidate supports of L vertices = complements of the facet vertex sets of D. The search in `gale_lowg2.cpp` checks necessary constraints on arbitrary injections of target vertices into supports, not guesses of geometric coordinates; it finds none on either shore. Face closures, all true-circuit surplus images, long-private-path quotas and anchored geometric cycle tests are developed in NONUNIFORM_GALE.md, JOINT_GEOMETRIC_CYCLES.md, and PRIVATE_HOLONOMY.md. If a subset contains or is part of a true minimal four-circuit, its quotient rank is bounded below by the independent three-element subfamilies; any union containing an entire such circuit has rank 3. The code uses only certified rank information and suppresses tests requiring an unknowable dependent sub-triple. Graph automorphisms used at this stage are *actual* dictionary automorphisms; true-factor coordinates are never maximalized.

To reproduce after initial geometry helpers in NONUNIFORM_GALE.md and the quota, plane, modpoint and exponent tables:
```sh
python3 ico_astra/gale_lowg2.py
python3 ico_astra/gale_g2two_catalog.py
g++ -std=c++17 -O3 -DNDEBUG=0 -UNDEBUG ico_astra/gale_lowg2.cpp -lgmpxx -lgmp -o /tmp/ico_lowg2
for n in 30 32; do
  /tmp/ico_lowg2 2000000 11 </tmp/ico_lowg2_${n}.dat > /tmp/low_g1_${n}.log
  /tmp/ico_lowg2 2000000 11 </tmp/ico_g2two_${n}.dat > /tmp/low_g2_${n}.log
done
```
The stored `gale_{lowg2,g2two}_{30,32}.log` have 52/26 and 35/35 completed NONE cases. A solver's OPEN or timeout would not be exclusion.
