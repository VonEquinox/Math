# Actual slack capacities exclude any two failed pentavalent balances on the polar icosidodecahedron

Let P be the regular icosidodecahedron and Z=P°. **In any width-eleven nonnegative factorization of the 30 by 32 slack matrix of Z, the two-equation local balance blocks at at least three of its twelve pentavalent vertices have nonzero residuals.** Thus an eleven-vertex bounded outer polytope realizing Z as a section, of any ambient dimension, must have at least three genuinely deficient pentavalent target vertices. There is no equivariance or occupancy assumption. This does not decide whether an unrestricted width-eleven factorization exists.

## Which equations are tested

Normalize the usual geometric slack matrix S of Z, with row indices that are the 30 vertices of P and target column indices that are the 32 facets of P. Z has 20 simple vertices and twelve pentavalent ones. At a pentavalent vertex j, the five incident slack row functions are affine and vanish at j. They span the three-dimensional space of affine functions vanishing at j; there are two relations among them. At a simple vertex there is no relation. Extend each such relation by zero on the other rows; this yields a 24 by 30 relation matrix A, with AS=0. Exact row reduction over Q(phi), phi²=phi+1, gives rank 21. Each of the twelve two-row blocks has a rank-two projection of the three-dimensional stress space ker(Aᵀ); deleting one block leaves the row space unchanged. Under the 120 symmetries of S there are three two-block-deletion orbits: (0,2) of size 30, (0,4) of size 30, and (0,6) of size six (antipodal pairs). These are orbit representatives of data, not a symmetry constraint on an unknown factorization.

Write S=UV. Block j is genuinely failed if either of its rows of AU is nonzero. If D contains every failed block, each column of U belongs to the pointed cone K_D={u≥0:A_outside_D u=0}. In a geometric outer section, a local relation evaluates to a linear functional on the quotient by the section, after centering an affine chart; it vanishes on the quotient points in any positive support lifting its incident target. A positive circuit which spans the quotient therefore makes the residual zero. A genuinely nonzero block consequently has no full positive-circuit lift, not merely a poor choice of representative circuit.

## A numerical, multi-column, multi-factor capacity lemma

Consider any nonnegative matrix S, with all candidate left vectors u in a fixed polyhedral cone K of the nonnegative orthant. Assign rational/nonnegative weights w_ij only to positive slack cells. Define the demand d_j=sum_i w_ij, D0=sum_j d_j. The total normalized charge in a true decomposition equals D0, since the charge to label l is sum_ij w_ij u_il v_lj/S_ij. Every summand is nonnegative.

For each factor l take the target columns j for which v_lj>0. All left coordinates in their zero slack incidence sets must vanish. Impose exactly these coordinate zeros on K and let F be the resulting face. Let R_F be the union of the supports of its extreme rays, and C_F all target columns whose forbidden coordinates are disjoint from R_F. The label's actual support is *contained in* R_F×C_F; optional entries have not been made positive. Enumerating every nonzero intersection of target-face ray masks covers all actual possibilities.

For each j in C_F set x=u_l v_lj. Then x belongs to F and 0≤x_i≤S_ij. Relax the constraint that the same u_l must work across all j: allow a completely independent x_j in this same F for each column. The resulting maximum charge is an upper bound on each actual label, not an approximate matrix factorization. If nonnegative integers b_i satisfy
  sum_i (b_i − w_ij) r_i/S_ij ≥ 0
for each extreme ray r of F, the claimed inequality holds for all x≥0 in F by conic linearity. Using x_i/S_ij≤1 gives sum_i w_ij x_i/S_ij ≤ sum_i b_i. Only i in R_F are used, hence no zero slack is divided by. We can also cap by d_j. Let C_Fj be min(d_j,sum b_i), zero outside C_F. If M bounds sum_j C_Fj on each face, at least D0/M labels are needed. LP discovery proposed the integers; the proof only checks signs over Q(phi) on exact rays and uses sums of integers.

**Duplicate-face lemma.** Group *all* true labels assigned to the same F. In a column their combined contributions still sum to an x_j in F with 0≤x_j≤S_:j, since all other labels are nonnegative. Thus this entire group obeys the SAME C_Fj and global M. If D0>10M, an eleven-label witness must use eleven different faces. Further, its chosen faces must cover every original positive cell, and for each j have sum_F C_Fj≥d_j. This is a joint capacity inequality on actual input values, not the ordinary fractional rectangle-cover bound and not an assertion of exact rank-one realizability for the column-relaxed variables.

## Exact verifications

| Allowed exceptional pentavalents | Actual extreme rays | Eligible faces | D0 | Unclipped per-face cap | Exact lower ratio |
|---|---:|---:|---:|---:|---:|
| none (also covers any singleton) |72|680|11,515,980|1,000,014|1,919,330/166,669 > 11|
| (0,2), orbit 30 |83|889|11,539,940|1,037,218|5,769,970/518,609 > 11|
| (0,4), orbit 30 |203|1,124|11,340,070|1,000,020|162,001/14,286 > 11|
| (0,6), orbit 6 |352|1,920|10,711,980|1,000,022|5,355,990/500,011, strictly between 10 and 11|

The 132/3456/4680/2746 exact ray inequalities are stored as dual prices and original-cell weights (~1.3/28/32/15 KB) in polar_value_exact_*.json. Check all actual simultaneous geometric symmetries on S and on every extreme ray up to a positive scalar before reusing prices on orbit members. The ray set is generated exactly over Q(phi) by equality-cut double description: retain zero-plane rays, and add the transverse positive combination of each pair of adjacent opposite-sign rays. For an orthant subspace cone, their minimal common face is the one with zeros outside their union of supports: adjacency holds exactly when no third ray lies there. An independent flat/Farkas closed-face catalogue is compared on all four instances.

Only the antipodal pair needs an integer step. Completion with eleven distinct faces requires each individual face to cover at least D0−10M=711,760 units of charge; 1,090 of 1,920 faces survive. For a prefix of selected faces let the unmet quotas t_j=max(0,d_j−sum_F C_Fj), and L labels remain. Their total necessary marginal gain is sum_j t_j. No remaining label gains more than M; thus each surviving prospect must gain at least sum_j t_j−(L−1)M. Missing positive cells must be covered even if their weight happens to vanish. Enumerate by choosing an unmet quota/positive cell and partitioning all completions according to their first selected incident candidate. Upper bounds from the top L gains or the total available for each column are safe. The exact search returned NONE in 37,552 nodes, with **zero** complete quota-and-cell-cover families; no private cell inequality was invoked. Independently, polar_cap_audit.cpp uses immutable covered-cell bitsets, reverse pivots/order and a residual loss budget and has no private-pair tests.

Thus the entire two-exception tier is excluded. This strengthens an older unsatisfiable proof for just the full cone, whose independent DRAT replay required 97,773,706 steps. The ~1.3 KB full-cone charge certificate alone now proves that part. Neither checker assumes the full Γ° constraint when a block may fail.

**Replay from workspace root:**
```sh
OPENBLAS_NUM_THREADS=1 python3 ico_astra/verify_polar_three_failed.py
```
It compiles the exact golden-field generator, verifies the orbit classification and four face catalogues, rechecks all dual prices, regenerates the original antipodal integer instance, and runs two exhaustive quota searches. The open original xc problem has known bounds 11≤xc(P)=xc(Z)≤12.
