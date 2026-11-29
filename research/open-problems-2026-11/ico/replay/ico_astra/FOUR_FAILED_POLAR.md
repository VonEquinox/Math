# At least four genuine pentavalent failures on the polar shore, in every dimension

**Theorem.** Let S be the positive-normalized 30 by 32 slack matrix of the regular rhombic triacontahedron Z, polar to the regular icosidodecahedron. For any width-eleven nonnegative factorization S=UV, at least **four** of its twelve two-equation pentavalent local balance blocks have A_j U≠0. Consequently at least four genuinely affected pentavalent vertices of any eleven-vertex section outer, of any ambient dimension, admit no full quotient-circuit lift. We make no symmetry assumption on U,V and do not infer that an available short circuit is actually used or that its residual fails.

The full proof through two possible failed blocks, including the precise AS=0 relations, the golden nonnegative cone Γ_D, independent-column dual certificates and a proof for the special antipodal pair, is in POLAR_NUMERIC_JOINT_CAPACITY.md. For clarity, every actual normalized value contributed to a positive cell is charged in proportion to its share of the *original input entry*, not its allowed rectangle mark. Within a common cone face F, allow independent actual columns x_j in F with 0≤x_j≤S_:j; this is a relaxation of one common rank-one shape. Nonnegative dual prices certify the maximum per-face per-column charge C_Fj by checking every actual extreme ray of F in Q(phi).

For the three-block tier, enumerate all 220 choices out of the twelve vertices, then quotient the original target labels by its exactly checked H3 symmetries. There are five classes. All their true Γ_D numerical ray families are included; an allowed row/column is never required to have a positive factor.

| Representative D | orbit size | D0, total original-cell demand | M, max per face | rigorous exclusion |
|---|---:|---:|---:|---|
| (0,2,4), including an antipodal pair |60|10,642,337|1,000,021|integer subfamily Hall bound|
| (0,2,8) |60|11,169,284|1,010,837|D0>11M|
| (0,2,16) |20|11,323,389|1,027,165|D0>11M|
| (0,2,18) |60|10,983,731|1,000,015|integer subfamily Hall bound|
| (0,4,12) |20|10,684,242|1,000,023|integer subfamily Hall bound|

The three integer exclusions use the necessary inequalities in POLAR_SUBFAMILY_HALL.md. For each selected family T and each target j, any actual aggregate charge is at most both sum_{F in T} C_Fj and the total charge available on the union of their allowed original rows. More generally for A⊆T the part supplied by A is bounded by that union weight and the complementary part by its own per-column caps. This is the finite-capacity Hall/max-flow obstruction on each column. To use it collectively, also limit each of L remaining distinct allowed faces to M across *all* columns. All three instances satisfy D0>10M, so no two actual labels can share the same recorded face: their sum remains in that face and below the actual S in each column. A genuine width-eleven solution must meet every original positive cell, not only those that have nonzero weight.

Every case is a concrete finite necessary-condition exclusion. In the independent reverse/pair Hall checker, (0,2,4) has 1,775 viable faces, permits 593,358 of 1,574,425 pairs, then returns NONE in 82,094 nodes; (0,2,18) permits 8,258 of 14,365 pairs and returns NONE in 43 nodes; (0,4,12) permits 984,878 of 2,790,703 pairs and returns NONE in 74,014 nodes. None reaches a full eligible family; hence no private determinant or approximate real-factor nonconvergence is used. A separate direct selected-family checker uses a different pivot order and does not prefilter every pair. Ordinary unweighted support counts or a sole time-limited integer search do not prove this theorem.

**Replay** (all table numbers/hits checked from original golden rays, all three integer instances rebuilt, both DFS algorithms run without deadlines):
```sh
OPENBLAS_NUM_THREADS=1 python3 ico_astra/verify_polar_four_failed.py
```
Use --full to also replay every smaller tier from scratch. This is independent of the five-dimensional exclusion and still leaves the unrestricted value between 11 and 12.

## The next tier has started, but is not complete
For D={0,2,8,16}, a four-pentavalent subset representing 30 of the 495 physical four-sets (one of 10 H3 orbits), the same unrestricted Γ_D and numerical shape relaxation excludes the whole orbit. Exact weighted demand is 10,898,106 and max per permitted common face 1,000,012, below scalar threshold 11 so an integer proof is essential. Of 3,952 possible faces, 708 survive the individual budget cut; only 105,493 of their 250,278 unordered pairs can reach the joint target budget. Two independent exact branch orders then reject every family: 1,997 nodes versus 1,932, neither reaches a terminal charged support cover. The extreme-ray/dual checks (27,176 inequalities across 5,600 column-orbit subproblems) are verified in Q(φ). Replay `OPENBLAS_NUM_THREADS=1 python3 ico_astra/verify_polar_d4_first.py`. No claim of a universal fifth failed block results.
