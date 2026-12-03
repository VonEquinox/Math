# Dimension-ten verification

Run these commands from this directory with Bash, Python 3.10 or later, and a GNU C++17 compiler. The C++ programs use the GNU standard-library umbrella header. Set `CXX` to the GNU compiler executable if `g++` resolves to a different compiler. Set `PYTHON` to the Python interpreter to be used by the launchers. NumPy is needed for the two-mask Walsh calculation and SymPy for the symbolic polynomial checks.

```sh
python3 -m venv /tmp/fourfold-ten-venv
. /tmp/fourfold-ten-venv/bin/activate
python -m pip install numpy sympy
export PYTHON="$(command -v python)"
run_dir="$(mktemp -d)"
```

## Exact censuses

```sh
"$PYTHON" verify_ten_odd_radical_jet.py
bash replay_ten_two.sh "$run_dir/two"
bash replay_ten_general.sh "$run_dir/general"
bash replay_ten_high.sh "$run_dir/high"
bash replay_ten_star.sh "$run_dir/star"
bash replay_ten_near.sh "$run_dir/star/general" "$run_dir/near"
bash replay_ten_six_short.sh "$run_dir/six"
```

- The first script checks the three trilinear identities on the canonical punctured Reed–Muller model.
- The two-even launcher regenerates all 288 binary models and tests the 139 that pass the geometry filters. It reports 8,183,136 frames, 16,048,320 physical lifts, 3,456 partial cores, and no full basis.
- The first weight family gives 147 over-threshold candidates of rank nine in the general run and 561 of rank nine in the higher-denominator run. The second family gives empty two-bit screens in all 30 odd-prime strata above 820. The direct determinant-four enumeration checks the other six strata.
- The near-top launcher rebuilds all 55 CRT strata from the second weight family's modular lists. The integer validator finds 1, 2, 3, and 5 odd spectra of weights 2124, 1992, 1860, and 1728, including the direct one-outsider calculation.
- The six-even launcher recomputes all 30 three-bit screens above 611 and checks four exact polynomial comparisons. The local derivations supply the kernel and height arguments used with them.

## Seven even denominators

```sh
bash replay_ten_eight_raw_cap.sh "$run_dir/eight-label-mask"
"$PYTHON" verify_ten_bound_shared_half.py
"$PYTHON" verify_ten_common_singletons.py
"$PYTHON" verify_ten_eight_raw_conditional.py
"${CXX:-g++}" -std=c++17 -O3 ten_common_low_cells.cpp -o "$run_dir/cells"
"$PYTHON" verify_ten_common_unmixed.py "$run_dir/cells"
"${CXX:-g++}" -std=c++17 -O3 ten_common_deep_mitm.cpp -o "$run_dir/deep"
"$run_dir/deep" 1
"$run_dir/deep" 2
"$PYTHON" verify_seven_common_transverse.py
"$PYTHON" verify_three_low_root_cubic.py
"$PYTHON" verify_seven_mixed_direct.py
```

The scripts regenerate the support-dependent capacity bounds and check 26 nonnegative integer certificate inequalities against the exact layer counts. The deep-cell search visits 81 and 182 fixed-row orbits for the two intersections, reports 0 and 538 modular matches, and performs a second pointwise test on those matches. In the latter intersection it retains 11 lists for each of the two possible repeated-low counts, with every nonzero support union contained in six labels. The last three scripts check ordinary and physical cubic coefficients, including the full off-diagonal correction in the mixed case.

## Eight even denominators

```sh
"$PYTHON" verify_eight_one_high.py
"$PYTHON" verify_two_high_jets.py
"$PYTHON" verify_eight_two_high_final.py
"$PYTHON" verify_eight_equal_raw.py
"$PYTHON" verify_ten_eight_two_raw.py
"$PYTHON" verify_eight_double_triangle.py
bash replay_ten_eight_repeat5.sh "$run_dir/repeated-rank-three"
"$PYTHON" verify_ten_eight_triangle_indep.py
"$PYTHON" verify_eight_independent_pairs.py
```

The two-mask check enumerates all 32 support geometries, then 12 equality geometries and 57,754 Walsh tuples. The repeated-mask rank-three replay regenerates 179,433 physical tables and tests 143,515 compatible joint models, with no final model. The separate triangle-plus-independent search has 736, 13,344, and 132,064 assignments in the three kernel dimensions, and only three dimension-two survivors. The manuscript gives the final contradiction for those three survivors and for the two remaining geometries of the two-mask check. The symbolic checkers validate the indicated algebraic identities and small Boolean cases. The dimension and character-block arguments are given in the manuscript and the [local derivations](../notes/dimension10/README.md).

The two-higher-row reductions in the manuscript also use the following exact expansions and low-mask checks.

```sh
"$PYTHON" verify_two_high_low_masks.py
"$PYTHON" verify_eight_paired_transverse.py
```

The first computes the factorizable quadratic types in ranks at most three for five and six lower masks. The second checks 600 rational expansions for the paired six-row case, including the exact pivot and the terms transverse to it.
