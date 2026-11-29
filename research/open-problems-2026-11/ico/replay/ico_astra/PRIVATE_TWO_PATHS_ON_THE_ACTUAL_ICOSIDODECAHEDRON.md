# A hand-checkable joint-capacity obstruction on the actual icosidodecahedron's slack matrix

Put φ=(1+√5)/2. Divide the real 32×30 slack by four, which preserves its nonnegative rank and admissible positive supports. Take rows (10,12,26,31,11) and columns (8,1,6,5,12), indices zero-based in ico_exact.json. The literal submatrix is

| row/column | 8 | 1 | 6 | 5 | 12 |
|---|---:|---:|---:|---:|---:|
|10|φ²|φ²|φ²|1|2φ²|
|12|φ²|φ²|φ²|φ³|0|
|26|1|φ³|φ|φ³|0|
|31|2φ²|1|2φ²|1|√5 φ|
|11|φ²|φ|φ|φ²|φ³|

The candidate support forces one rank-one label to be private on the path (10,1),(12,1),(12,6),(26,6),(26,8), a second distinct label on (10,5),(31,5),(31,12),(11,12),(11,8). In each path the three odd-position entries multiply and the two even-position entries divide, so at the common target (10,8) their **actual required** contributions are respectively φ and √5. In contrast, the strongest direct opposite-private-pair lower bounds at that cell provided by *these five marked anchors per label alone* are φ²·1/φ³=1/φ and 1·φ²/φ²=1. Their sum is φ, less than the available φ². The exact true joint sum φ+√5 exceeds φ² by √5−1. Each summand individually is strictly less than the target.

This is not a disguised single-label inconsistency. On rows (10,12,26) and columns (1,6,8) the first label's forced block is the outer product (1,1,1/φ)⊗(φ²,φ²,φ). On rows (10,31,11) and columns (5,12,8), the second's forced block is (1,1,φ²/√5)⊗(1,√5φ,√5). In both rectangles all nine forced entries are nonnegative and ≤ the actual slack, including every nonprivate corner. The two rectangles intersect solely at (10,8). In particular all private-cell pair inequalities within either label hold.

If a **complete proposed literal-support pattern** rather than a set of forced marks is desired, take just the two rectangles and one additional one-cell label at every other positive cell not filled exactly by the single forced rectangle there. Do not put a singleton at the common target. Then the first label has one extra saturated private cell (10,6); its best direct pair lower at the common target becomes φ instead of 1/φ, so the sum of the two direct pair lower bounds becomes **exactly** φ+1=φ², still no strict contradiction. All other shared cells belong to a single main rectangle plus a singleton, with genuine strictly positive room for the singleton, and every single-label constrained block fits independently. Only the simultaneous genuine path sums overdraw. This construction concerns support feasibility, not a uniform width-eleven lower bound or an assertion that this particular artificial completion is optimal.

**Replay:** OPENBLAS_NUM_THREADS=1 python3 ico_astra/physical_double_path_witness.py. The stored two paths were discovered by a search but the verifier reconstructs all field entries, every 3×3 comparison, all pair tests, both exact normalized path products, and the strict overdraw from scratch. No Gale enumeration, stopping rule, claimed solver status, or floating-point approximation enters the contradiction.
