# Dimension-eight trace census

From the paper directory, use Python 3.10 or newer and GNU C++17.

```sh
python3 verification/dimension8/replay_eight_census.py
```

Use `--compiler g++-16` if GNU C++ is installed under that name. Both implementations enumerate primitive normals on nine augmented labels and record the denominator, sorted signed numerators and four layer counts. The replay uses a temporary directory. It checks uniqueness and compares all 428,449 noncut records individually.

Pass `--output-dir PATH` to retain the generated catalogs, for example to use `primary.tsv` in the [dimension-nine capacity replay](../dimension9/capacity/README.md).

- `eight_positive_normals.cpp` uses a seven-coordinate positive prefix, subset-sum multiplicities, and exact rank modulo 127 to obtain 3,287 nonzero absolute patterns. `eight_signed_profiles.cpp` expands inequivalent signs and inserts the zero-coefficient types from `../dimension7/seven_augmented_orbits.tsv`.
- `independent_census.cpp` directly enumerates all 5,235 lower-dimensional orbits for the zero-coefficient case over the numerator box \([-14,14]\). For the nonzero case it uses six-coordinate prefixes, a separate 64-bit subset mask for each prefix sum, and four shifted target sums for each admissible choice of the final three entries. It tests rank modulo 257 and generates sign patterns by choosing the number of negatives in each equal-magnitude group.

The rank computations are exact because 127 and 257 exceed the Hadamard bound 76 for an eight-dimensional Boolean minor. Both signed catalogs have 82,974,313,665 labeled noncut traces. The layer weight \((75,15,7,3)\) has single-plane caps 816 for odd denominator and 480 for even denominator.

The replay also checks the high-area orbit types and the weight cutoffs used in the five-even argument. At the first weight thresholds it counts 13 orbits with denominator one, 696 with denominator two, and 184 with denominator four. The last group has weight at most 336.
