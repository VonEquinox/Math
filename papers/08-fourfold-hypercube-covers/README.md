# Fourfold hyperplane covers of the Boolean cube in dimensions six to ten

The article determines \(f(n,4)=n+6\) for \(6\le n\le10\), where \(f(n,4)\) is the minimum size of a multiset of real affine hyperplanes avoiding the origin and covering every other vertex of the Boolean cube at least four times. The upper bound is an explicit construction. The lower bound combines arithmetic identities, binary eligibility codes, and exact finite enumerations.

## Build

Run `pdflatex -halt-on-error main.tex` from this directory until its cross-references stabilize. A clean build normally takes two or three passes. The article uses standard LaTeX packages and an embedded bibliography.

## Shared arithmetic

Section 2 gives the cubic identity, the four-even and five-even exclusions, and the zero-, one-, and two-higher reductions for six even denominators. The [source guide](verification/notes/universal/README.md) lists the proof files corresponding to the five-even dependency table. The derivations retain the original physical-coordinate power substitutions during each exact pivot.

From this directory, use Python 3.10 or later to run the bounded checks used for one and four even denominators and the five-even endpoint.

```sh
python3 verification/universal/verify_one_bad.py
python3 verification/universal/verify_four_five_bit.py
python3 verification/universal/verify_five_shared_mod4.py
python3 verification/universal/verify_five_final_two_slopes.py
```

The one-even script checks 4,944 parity-check column sets. The four-even script obtains zero surviving five-bit syndrome patterns. The two five-even scripts check the four-label residue table and the two surviving short slopes of the final comparison. With SymPy, `verify_six_one_high_jets.py` and `verify_six_two_high_jets.py` in the same directory also check the corresponding expansions on ten and 48 deterministic inputs, respectively.

## Dimensions six and seven

These scripts use Python 3.10 or newer and a GNU C++17 compiler. The six-dimensional search also requires NumPy and SciPy. Select the compiler with `--compiler` or `CXX` when `g++` resolves to another compiler.

```sh
python3 verification/dimension6/replay_f6.py
python3 verification/dimension7/replay_f7.py --both --jobs 4 --independent-census
```

- Dimension six regenerates both trace catalogs, checks the Walsh coefficients from the orbit data, and enumerates the cover envelopes and their lifts. The output has 2,629 five-dimensional traces, 223,559 six-dimensional traces, and 53 envelope multisets across eight feasible cut graphs. The 50 marked cases give zero lifts after 43,845 nodes. The numerical LP proposes integer weights, so envelope node counts can vary by solver version.
- Dimension seven regenerates the odd-code and two-even models and checks all candidate bases over \(\mathbb F_3\) and \(\mathbb F_{1009}\). The shared models yield 4 and 10 seed orbits for the all-odd case, and 72 models and 884 seeds for the two-even case. There are zero survivors in both modular checks. The independent capacity enumeration uses the Hadamard box and exact integer layer counts and reproduces the caps 153 and 90 and the 715 failed four-plane combinations.

## Dimensions eight to ten

Run the eight-dimensional census and its all-odd, two-even, and five-even checks from this directory. These commands use Python 3.10 or later and GNU C++17. Set `CXX` to select the compiler.

```sh
work_dir="$(mktemp -d)"
python3 verification/dimension8/replay_eight_census.py --output-dir "$work_dir/eight"
bash verification/dimension8/odd/replay.sh
python3 verification/dimension8/two/replay.py --compiler "${CXX:-g++}" --jobs 4
bash verification/dimension8/five/replay.sh "$work_dir/eight/high-mass.tsv"
```

The two census implementations independently regenerate and compare every one of the 428,449 noncut orbits, including the signed primitive normal and all four layer counts. They use different subset-sum enumerators and rank primes. The second also regenerates the lower-dimensional types with a zero appended. See the [census instructions](verification/dimension8/CENSUS.md) for bounds, inputs and expected results.

The all-odd replay regenerates 130 seed orbits and 43,848,808 rooted bases. The area condition leaves 40,435, and rank checks over both \(\mathbb F_3\) and \(\mathbb F_{1009}\) reject them all. The [two-even replay](verification/dimension8/two/README.md) builds 120 models and runs both searches for a physical basis in each model. Both have zero area survivors. The five-even replay uses a census-derived candidate table and reproduces the capacity comparisons \(9939<9940\), \(598<600\), and \(186<224\).

```sh
bash verification/dimension9/odd/replay.sh
bash verification/dimension9/two/replay.sh
```

The nine-dimensional [all-odd rank check](verification/dimension9/odd/README.md) and [two-mask section and lift search](verification/dimension9/two/README.md) regenerate all their inputs. The [contraction and capacity calculations](verification/dimension9/capacity/README.md) use a freshly generated eight-dimensional catalog together with integer witness tables. The [dimension-ten instructions](verification/dimension10/README.md) give the commands for the exact censuses, residue strata, and subcases with seven or eight even denominators.

The exact value of \(f(11,4)\) remains between 16 and 17, inclusive. The eventual Clifton–Huang formula remains open here.
