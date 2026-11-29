# Polar full-vertex obstruction by refined numerical rectangles

Let Z be the polar of the regular icosidodecahedron. Its 32 vertices correspond to the 12 pentagonal and 20 triangular facets of P; Z has 30 facets. An eleven-vertex outer Q is not assumed to have any symmetry.

For a three-flat section Z of Q, every original facet inequality extends to an inequality on Q. If a target vertex admits a positive quotient circuit of full quotient rank c, then all linear dependencies among its incident affine slacks hold on every outer label: their extensions vanish on the target flat and on all supporting generators of the incident positive dependence, whose quotient vectors span the quotient. The 20 degree-three vertices give no local dependencies. The other 12 have two each; their 24 relations have rank 21, so when they all hold the possible nonnegative left-factor labels lie in a 9-dimensional cone Γ°∩R₊³⁰. Numerical normalization need not make the target regular in a new coordinate system: the supplied golden-field slack table and its exact zero loci are used.

Given a label used on J target columns, it must vanish on the union of their incident target facets. Enumerate by repeatedly adjoining one of the 32 incidence blocks and taking its linear span closure on Γ°. There are 865 proper nonempty flats. Exact Q(φ) rank for every representative and positive-relation certificates on each improperly large support yield 680 possible numerical support rectangles; each genuine factor support is **contained in** one of these rectangles. Closure under actual target H3 symmetries is used solely to shorten certificate arithmetic, not as an assumption on Q. Verify with `OPENBLAS_NUM_THREADS=1 python3 ico_astra/verify_polar_full_rects.py replay`.

For a fixed bound k on the minimum number of used labels at each target vertex, choose at most eleven rectangles from this list, with repeated rectangles allowed, covering all 840 positive cells and each column by ≥k slots. Inflation preserves these necessary conditions. A further valid restriction: if one rectangle is selected and two of its cells (i,j),(a,b) are singly covered in the inflated covering, they must be private in the original factorization. Rank one and nonnegativity give
```
S_ij S_ab ≤ S_ib S_aj.
```
If strict reverse inequality holds, we impose "rectangle not selected OR first cell multiply covered OR second cell multiply covered." **No optional numerical contribution is inferred from an allowed mark.** An inflated singly covered original cell had at least one actual label and that unique one is now forced; multiply covered ones trigger no pair constraint. We cap multiplicity at max(2,k): were a rectangle selected more often, truncating to that count preserves cell coverage, multiply-covered bits and column occupancy. Threshold bits are unary. The prefix counter variable y(i,t) is equivalent to occupancy at least t among its first i inputs via y(i−1,t) OR (x_i AND y(i−1,t−1)). The total-budget counter enforces at most eleven. All checksum/completion checks verify the negative literals too, not just numerical upper bounds.

**Result.** For k=3 (and k=4 separately) this relaxation is UNSAT after retaining just 18,338 (respectively 3,600) exact private-pair clauses. The 3-occupancy formula is 244,602 variables / 881,283 clauses; 4-occupancy is 271,238 / 967,781. Flat DRAT outcomes are independently verified. In particular, Z has no width-11 five- or six-dimensional outer realization in which every target vertex admits a full quotient circuit; other source vertices/degeneracies can be present. More generally it suffices that all 12 nonsimple target vertices' local dependencies hold and each of the 32 chosen target lifts use ≥3 (respectively ≥4) slots. We have **not** excluded arbitrary Z sections in either dimension.

From project root with Python/Numpy/SciPy and drat-trim:
```sh
OPENBLAS_NUM_THREADS=1 python3 ico_astra/verify_polar_full_rects.py replay
for k in 3 4; do
 OPENBLAS_NUM_THREADS=1 python3 ico_astra/cone_cover_sat.py 32 $k refined
 OPENBLAS_NUM_THREADS=1 python3 ico_astra/verify_polar_refined_cuts.py $k
 gzip -dc ico_astra/polar_cone_refined${k}.drat.gz >/tmp/ico_polar_check${k}.drat
 drat-trim /tmp/ico_polar_ref${k}.cnf /tmp/ico_polar_check${k}.drat
done
```
Re-generating the small learned cut list is optional. Source file polar_refined_driver.cpp uses CaDiCaL to select an ordinary cover then adds only necessary exact pair cuts. The verifier reconstructs each cut and its cell/multiplicity indices independently of that driver.

## Stronger: no per-column occupancy requirement; ≥2 pentavalent actual failures

This supersedes the weaker occupancy assumption above. The same 680 Γ° rectangles cannot cover Z's complete positive slack table with eleven factors satisfying just the ordinary original-cell coverage and the private-pair determinant necessities. NO lower bound is imposed on the number of labels in a column other than its containing positive cells. Build with 2 unary copies per rectangle only to preserve whether a cell has ≥2 supports. The 18,338 independently checked determinant cuts, 212,854 variables and 764,743 flat clauses have a separate static binary DRAT proof; drat-trim verified the core with 97,773,706 resolution steps. See polar_refined1_drat.log.

Of Z's 32 target vertices, 20 are simple and 12 are pentavalent. Each nonsimple vertex contributes two scalar local relation rows. The 24 by 30 joint relation matrix has rank 21. Its stress matrix is 24 by 3. On each of the 12 distinguished pairs of rows the stress restriction has rank two; hence deleting just those two equations leaves their joint rank unchanged. This is checked directly over Q(φ). Thus if at most one pentavalent vertex had an actually violated local relation, every label still satisfies all 24, contradicting the static proof. Therefore **every eleven-vertex outer section of Z, in any dimension and for any valid extensions of its original facets, needs at least two pentavalent target vertices with actual failed local relations.** Neither vertex admits a full positive-circuit lift. Arbitrary numbers of nonfull three-valent vertices cannot substitute. This does not certify failure sets with two or more pentavalent vertices.

Additional replay:
```sh
OPENBLAS_NUM_THREADS=1 python3 ico_astra/polar_partial_gamma.py
OPENBLAS_NUM_THREADS=1 python3 ico_astra/cone_cover_sat.py 32 2 deg1 refined
OPENBLAS_NUM_THREADS=1 python3 ico_astra/verify_polar_refined_cuts.py 1
gzip -dc ico_astra/polar_cone_refined1.drat.gz >/tmp/ico_polar_verify_noocc.drat
drat-trim /tmp/ico_polar_ref1.cnf /tmp/ico_polar_verify_noocc.drat
```
