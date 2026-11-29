# Nine genuinely failed balance equations are necessary for the original P

**Theorem.** In a width-eleven factorization S=UV of the regular icosidodecahedron's 32 by 30 slack matrix, at least nine rows of AU are nonzero, where A is the 30 by 32 local rhombus balance matrix (one row per vertex of P). Equivalently, the eleven-vertex outer-section model, in arbitrary dimension and without symmetry, must contain at least nine target vertices which admit no full spanning positive quotient circuit and actually fail their balance. Not every vertex with only deficient lifts must fail its balance. The unrestricted choice between 11 and 12 remains unresolved.

Refer to EIGHT_FAILED_BALANCES.md and SEVEN_FAILED_BALANCES.md for the proofs of the reduction to cyclic support sets, the independent rank-based versus ray-based double descriptions, and the smaller support tiers.

## The new eight-failure tier

Enumerate cyclic eight-sets of the 30 physical stress rows by their 15 projective directions, doubling a projective coloop at its antipodal copy; group by the 120 original H3 target symmetries (not by a putative symmetry of U). This gives 16,416 representative sets, covering **1,921,725** physical sets. For each D, impose all balance equations outside D, enumerate all rays of the resulting orthant cone and all closed support rectangles containing a genuine factor. Compare separately to a second reverse-order kernel-rank double description. Positive cell weights are rational and checked exactly on every candidate rectangle:

| Exact rectangle-weighted demand, when each rectangle has capacity one | representatives | physical sets |
|---|---:|---:|
| strictly above 11 | 16,388 | 1,919,895 |
| exactly 11 | 15 | 1,020 |
| strictly between 10 and 11 | 13 | 810 |

The first group is impossible. For the last 28, average the exact cell weights over the stabilizer of D and clear denominators. For two unwieldy denominators round all cell weights **down** to multiples of 10⁻⁸ and recompute total demand and the maximum label capacity from scratch. All resulting weight systems have D0>10M. Hence any eleven allowed rectangles covering the cells must be pairwise distinct (otherwise ten rectangles cover them, contradicting the weighted inequality). No factor imposes positivity on every allowed rectangular cell.

Enumerate distinct rectangle covers by the unmet weight budget: if L slots remain, a candidate must newly cover at least remaining_demand−(L−1)M. Test availability and the sum of the L largest marginal gains, then partition on an uncovered cell using the first selected candidate in its incidence list. At a full cover, a cell covered by only one allowed rectangle is necessarily privately supplied by that actual factor: because other factors are zero at that cell, its guaranteed contribution is the exact original slack. If two such cells belong to the same factor, their product cannot exceed the product of the two cross slacks. The determinant comparison is exact in Q(phi) and used only on forced private cells.

Total 98,989 nodes across 28 cases. Nine cases contained no eleven-rectangle cover; 17 had one and two had two before pair tests. Each of the 21 full candidates has an exact violated private inequality. All 28 return NONE. This is not a claim that a surviving rectangle cover would be a factorization.

**Replay** (several minutes; the no-deadline weak cases take seconds):
```sh
OPENBLAS_NUM_THREADS=1 python3 ico_astra/verify_nine_failed_P.py
```
For previous tiers use verify_seven_failed_P.py --full and verify_tier_P_dd.py 7. Primary compact logs are gamma8_dd_rank_0/1/2.log and gamma8_dd_weak_final.log. A separate test_quota_cover.py compares the integer/refined search to brute-force controls. The nine-exception tier is separate and is not used in this theorem.
