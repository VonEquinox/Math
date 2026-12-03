# Universal observation thresholds for nonnegative matrix completion

`main.tex` and `enumeration.tex` specify the proofs and the finite algorithms used for the exact thresholds \(K(4),\ldots,K(7)\). The `verification` directory contains the source needed to reproduce the finite results. The programs generate every required support and sign case from its rank and observation budget.

## Build and verify

Run `pdflatex main.tex` twice in this directory to build the manuscript. For the finite computations, use Python 3.10 or newer and GCC or Clang with C++17, population count intrinsics and `__uint128_t` support. The Python tools use the standard library. `CXX` selects the C++ compiler and defaults to `g++`. Keep Python and C++ assertions enabled.

```sh
cd verification
unset PYTHONOPTIMIZE
run_tmp=$(mktemp -d)
python3 -B verify_threshold4.py
python3 -B verify_threshold5.py
python3 -B verify_threshold6.py
python3 -B verify_rank7_lower.py
python3 -B verify_rank7_33.py
python3 -B run_rank7verified.py 34 --workers 2 --out "$run_tmp/m34"
python3 -B run_rank7verified.py 35 --workers 2 --out "$run_tmp/m35"
python3 -B verify_rank7_small.py "$run_tmp/m35" "$run_tmp/low" --workers 2
```

The first five commands verify ranks 4–6 and the rank-seven budgets through 33. The next two generate all support shards at budgets 34 and 35 and check the surviving sign assignments with at least 15 positives. The last command reuses the budget-35 support output and checks the surviving assignments with at most 14 positives. The high-positive budget-34 run finds one complete assignment, and it has 21 positive observations. The last two commands are needed for the full budget-35 check. Worker counts affect scheduling.

## Output and checker interface

For budget 34 or 35 a shard named `p_q_index` uses the row count `p`, column count `q` and zero-based residue `index`. The manuscript specifies the moduli and degree sequence order. The drivers require success from every executed stage and check their counts and failure streams.

- The support generator `enumerate_rank7stream.cpp` emits one line per canonical support with consistent forced signs. Each line contains `q` decimal integer column masks. Bit `i` of mask `j`, starting at zero, marks cell `(i,j)` as observed.
- `universal_colors7.cpp` reads this stream and verifies each successful support coloring by rebuilding its rectangles. It forwards the uncolored lines in `p_q_index.sign`.
- `symbolic7.cpp` reads those lines and enumerates the complete assignments surviving the sign tests. An emitted case appends ` : mask` to its support line. The decimal sign mask numbers observed cells by increasing column, and by increasing row within a column. Its set bits mark positives. The default mode writes the high-positive assignments to `p_q_index.residual`. `--low-positive` sends the complementary assignments to the second verifier.
- `explicit7.cpp` reads these signed cases and searches for at most seven forest rectangles. It rebuilds their observed edges, checks that all their observed edges are positive, verifies acyclicity, and checks that the rectangles partition the positive cells. The driver rejects an unverified case or a nonempty `.fail` file.

The budget-34 acceptance totals are 20,024,257 support orbits with consistent forced signs, 13,892 uncolored supports, and one certified complete sign assignment. The budget-35 totals are 92,573,609 such orbits, 1,099,467 uncolored supports, and 23,651 complete assignments. The two budget-35 checker outputs certify 21,881 and 1,770 assignments respectively, with zero unresolved. The number of visited Boolean nodes can vary with the ordering of equal-priority branch variables.
