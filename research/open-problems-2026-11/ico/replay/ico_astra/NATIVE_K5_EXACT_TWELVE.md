# Exact nonnegative rank 12 for the five-node coefficient matrix

**The result.** Let S be the 32×30 slack matrix of the regular icosidodecahedron, and let A send its 32 facet coordinates to the 30 native triangle-versus-pentagon balances. Index the 30 balance rows by the previously verified directed edges of K₆. For a fixed node v, impose the ten equations (Au)_e=0 for the two orientations of every edge incident to v on each nonnegative left factor u. The least width of a factorization of S subject to these equations is exactly **12**, for any choice of v. Equivalently, the explicit real 24×30 coefficient matrix X₅ obtained from the primitive rays of this cone has ordinary rank **5** and ordinary, unrestricted **nonnegative rank 12**. No invariance of any individual factorization is assumed, and the lower bound is over the reals.

This shows an unrestricted eleven-factor representation of S, if it exists, must have true failed directed balances meeting **all six** K₆ nodes. We have not proved that the entire regular icosidodecahedron has extension complexity 12: without the ten extra balance equations its certified interval remains 11–12.

## Connection to the actual original matrix

With one node's ten required balances, the 32-coordinate nonnegative cone has 24 primitive rays. For every actual column of S, the cone face allowed by its zeros has linearly independent primitive rays, so every coefficient in the ray lift X₅ is forced. The original slack factors as S=R X₅ with the exact nonnegative matrix R of primitive rays. A factorization of X₅ therefore gives the desired constrained factorization; conversely decompose each true left factor of any constrained product in the primitive rays. Its product with the true right factor gives a coefficient matrix, necessarily the same X₅ by uniqueness. The six node choices are actual physical target relabels. See `native_graph_failure_theorem.md` for the original ray and reversal audit.

Two opposite, disjoint right profiles of X₅ are mandatory and can be separated at width eleven. Deleting their dedicated rows and subtracting their contributions gives the real 22-row nine-label pencil Y(a), with ten fixed rows F and twelve individually varying rows. For each variable row i, Y_i(a_i)=X_i−a_i h_i, where h_i is either the positive or the negative part of a genuine five-fold height. Interpolation slopes a_i are arbitrary admissible reals. The unique rank-four member a_i=1 for all i already has nonnegative rank ten. Its explicit ten-factor product, plus the two original hinges, gives a twelve-factor product of X₅; `verify_native_k5_true12_upper.py` verifies all 720 cells over Q(φ) and exports `nativeGraph/K5fullX5_exact12.json`.

The rest of the lower bound concerns every other choice of a, hence rk Y=5. The previous proved reductions, with the corrected initially unmarked real source slots included, are in `NATIVE_K5_RIGHT_RANK_SEVEN_ONLY.md`. In any hypothetical Y=UV of width nine,
* rk(U_F), rk(U), rk(V) = 6,7,7. Its nine right profiles generate a seven-space. The twenty true fixed-facet interpolation residuals C induce a full two-dimensional quotient of that seven-space, whose kernel therein is the five-space K=Row(X₅).
* All nine projected right-profile vectors p_k are nonzero. Their positive circuits are opposite pairs or positive triples; every such circuit's actual physical row lies in K, regardless of whether it is ultimately used as a mark. Every genuine row has nonnegative coefficients balanced on these two-vectors.
* Exactly two or three of the ten fixed facets can be disturbed: on each disturbed facet the two residual equations have a common rank-one quotient with its own kernel line, and only factors on that line can supply that facet. An opposite pair on that line from an actual positive row is chosen. Distinct disturbed facets require different pairs. Their kernel lines may coincide, but altogether at least two different lines must occur.

## The 21 physical marks

Each fixed row is an unshared extreme ray of K∩R⁺, requiring its own positive circuit. Among the twelve variable rows, each must use a nonhinge circuit; otherwise Y_i(a_i) would be proportional to h_i, which its nonzero image modulo the two hinges forbids. A nonhinge circuit contributing to row i lies in the two-space span(X_i,h_i), by the native zero restrictions. Distinct variable rows have nonproportional images modulo both hinges except for just the axial pair of rows 13 and 15 (independent check of all 66). No fixed ray can be supplied by a circuit doing double duty for a variable row, by their genuine matrix zero patterns. Thus at least 21 distinct positive circuits are required. We separately allow distinct or shared positive circuits for the two axial rows; shared does not assert that their **full** rows are proportional.

For a nonhinge mark in variable row i, let b_i=min_{j:h_ij>0}X_ij/h_ij. Its nonnegative physical circuit image w admits w=α(X_i−t h_i) with α>0: on a positive coordinate of X_i where h_i vanishes, α cannot be negative or zero. One has t≤b_i by nonnegativity on the hinge support. Thus
```
support(X_i−b_i h_i) ⊆ support(w) ⊆ support(X_i).
```
For fixed rows both endpoints are exactly support(X_i). If a circuit supplies both axial rows, its upper support is the intersection of their true upper supports and its common lower support is the checked identical axial cap support. All these are **upper/lower bounds**, not presumed equalities on optional entries.

Represent distinct ordered projective axes by ±(1,j). This is a sign-order representative, not a metric assumption about the real p_k: in rank two, all positive pair and triple supports depend only on projective order and signs. Enumerating all nine signed multiplicities with at least two bidirectional axes and at least 21 positive circuits gives fifty types up to cyclic order and reflection. All 165 raw two-/three-facet sets are covered by thirteen genuine target-symmetry representatives. For each, independently enumerate injections of its genuinely disturbed fixed facets into opposite pairs such that at least two kernel directions occur. This specifies which local equations *every individual* profile satisfies or fails. Allow both axial choices whenever enough distinct circuits exist. Complete states:

| actually disturbed fixed facets | distinct axial marks | shared axial mark |
|---|---:|---:|
| 2 | 310 | 720 |
| 3 | 144 | 912 |

Total **2,086**. This exhausts only combinatorial necessities and makes no assumption on continuous angular values, circuit amplitudes, the real heights a_i, or target symmetry of the solution.

## Two independent support proofs (and a third SAT encoding)

For a slot k, let D_k consist of the disturbed fixed facets whose actual kernel line differs from p_k's line. We know C_f(v_k)=0 for f outside D_k and C_f(v_k)≠0 on each f in D_k. The pointed cone Γ(D) of nonnegative profiles satisfying all equations outside D is defined at the **true thirty native columns**. Twenty-eight physical masks D occur. For Γ(D) and the five-space cone K∩R⁺, compute all supports of extreme rays exactly over Q(φ). K∩R⁺ has 33 rays; the independent checker instead directly tries all 27,405 possible active four-constraint sets in K. For every one of the 28 local Γ cones, another implementation rebuilds the equations from an independently reordered native row basis and uses a rank-based double description. All resulting support sets match element by element.

Given an upper allowed support B for a slot, the union of compatible ray supports R⊆B contains its true support. Each genuine uncalibrated requirement f∈D needs at least one compatible ray violating C_f. An extreme ray of Γ(D) lies in the narrower Γ(D\{f}) precisely when its support is also an extreme-ray support there. Indeed any nonzero point of either cone supported inside a Γ(D) extreme-ray support is on that very ray. The common coordinates of all these compatible *violating* rays are compulsory at that slot. For **every** positive circuit J the componentwise positive circuit coefficients imply
```
support(w_J) = ⋃_{k∈J}support(v_k),   w_J ∈ K∩R⁺,   w_J ≠ 0.
```
This couples the true slots through the same native rowspace; the equation for all circuits is imposed, not just for marked ones. Each native row receives a distinct permitted mark (except the specifically shared axial alternative). When a positive target coordinate has only one possible supplier in a circuit, it is forced on that supplier. No numerical LP values enter the terminal proof.

The first search uses exact integer bitmask closure, matching and direct target-mark branching; all 2,086 states terminated with **no** surviving support, including the final ten crossing a first exploratory 3,500-node cutoff. The alternate search treats the 9 actual factors and each of the 21–24 physical circuit images as separate interval variables, imposes ray-union and OR constraints independently, reverses candidate orders and redoes every state. It excludes all 2,086 in 335,659 visits. A third logically independent SAT formulation selects extreme rays per real slot and per physical circuit, equates bitwise supports via OR, and requires an injective mark assignment. It can be replayed separately; no unfinished SAT run is needed for the two complete proofs.

## Reproduction and scope

From `ico_astra`:
```
OPENBLAS_NUM_THREADS=1 PYTHONPATH=.:../ico_mining python verify_native_k5_exact12.py
```
This regenerates the critical data, rebuilds the exact five-space/28-cone inputs independently, checks the entire finite cover, runs the complete two different terminal engines, verifies that every honest state has terminal exclusion rather than a cutoff, and verifies the matching upper. The earlier long/optional prerequisite replays are linked from `NATIVE_K5_RIGHT_RANK_SEVEN_ONLY.md` and `NATIVE_K5_AFFINE_PENCIL_EXACT_TEN.md`. Optional third solver uses `verify_native_k5_true21_cnf.cpp` and CaDiCaL. No assertion on unrestricted xc beyond 11–12 follows.

**Stronger local implication.** At any of the six native K₆ nodes in *any* width-eleven factorization of S, let s be the rank of the actual factor balance residuals restricted to its incident edges and m the number of factor columns with nonzero restricted residual. Then m≥s+4≥5. Normalize the cone of positive dependencies on the m nonzero residual columns to sum=1. Its dimension is m−s−1 (a strictly positive feasible vector comes from summing all target columns). If it were at most two, its at most m coordinate facets would yield at most m vertices. Replacing all m modes by the calibrated profiles from these circuits would keep width ≤11, but make this node perfectly balanced, contradicting the five-node lower bound. If s=1 a sign split into a,b nonzero labels requires ab>a+b. This is necessary, not a connectivity classification.

**Canonical upper control.** The standard six-axis width-twelve zonotope factorization of S is actually balanced on *all* thirty native equations, not merely those incident to one node. `verify_native_universal_balanced_upper12.py` reconstructs the 32×12 and 12×30 nonnegative factors, checks every one of the 960 original S entries, and verifies all 360 entries of AU are exactly zero over Q(φ). In particular the least width is also twelve for the fully balanced problem, and any intermediate constraint requiring balance at one whole node has the same exact width.
