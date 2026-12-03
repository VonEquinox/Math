# Exact hyperplane covers in dimensions six and seven

`main.tex` gives the formula for \(f(6,k)\) at every positive integer \(k\)
and the computer-assisted proof of \(f(7,7)=20\). The lower-bound archive
is pinned to commit `85be6839926e0b1eec27618f212fba5f1f9d1f49`.

## Build the paper

Run `pdflatex -halt-on-error main.tex` twice in this directory. The document
includes its bibliography, all construction tables, and the finite
lower-bound reductions.

## Upper-bound certificates

Run from this paper's directory with Python 3.

```sh
python3 verify_constructions.py
```

Each explicit plane in `constructions.json` is
`[normal, right_hand_side, multiplicity]`. A `sum` entry specifies the
multiset union of two earlier covers. The checker expands every entry
and substitutes at each point of the original Boolean cube. It checks all
51 six-dimensional sizes, including exactly 20 hits at every nonzero point
in the 49-plane block, and the 20-plane seven-dimensional construction.
Adding that block to the cases \(k=32,\ldots,51\) proves the upper bounds for
all \(k\ge32\). The same equations appear in `constructions.tex`. No solver
is needed to check the constructions.

The earlier `check_all_k.py` expects archived files such as
`upper-4-12-weight1.json` and `upper_bridge/k32.json` that are absent from
the pinned snapshot. The new verifier uses the explicitly bundled
constructions.

## Six-dimensional lower bounds

The starting point is the repository root. In the examples below, `python3`
should be Python 3.10 or newer. Use a GNU C++ compiler with C++17 support
through `CXX` when the driver accepts it. On macOS set it to a Homebrew
`g++` binary if Apple's `c++` cannot compile a GNU-header-based source.

```sh
repo="$PWD"
proof="$repo/research/open-problems-2026-11"
cube="$proof/cube6/astra_cube6"
paper="$repo/papers/07-six-and-seven-dimensional-covers"
scratch=$(mktemp -d)
```

The manuscript gives the harmonic argument and the cited values for
\(k=1,2,3\). Its elevenfold proof uses the coefficient table also checked
by `verify_walsh.py` in the same directory as `replay31.py`.

### Fourfold

The fourfold appendix gives the whole proof, including the no-cut
Walsh obstruction and the enumeration in dimensions five and six. To
regenerate the envelopes and lifts, restore the computational sources
and run:

```sh
python3 "$proof/clifton4/portal/restore.py" --out "$scratch/clifton-four"
cd "$scratch/clifton-four"
export CLIFTON5_CATALOG="$scratch/planes5.txt"
export CLIFTON6_CATALOG="$scratch/planes6.txt"
export CLIFTON_OUTPUT="$scratch/results"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -std=c++17 -O2 astra_clifton4/real_types.cpp -o "$scratch/trace-gen"
"$scratch/trace-gen" 5 "$CLIFTON5_CATALOG" > "$scratch/orbits5.tsv"
"$scratch/trace-gen" 6 "$CLIFTON6_CATALOG" > "$scratch/orbits6.tsv"
python3 astra_cube6/small/verify_no_cut.py
python3 astra_clifton4/enumerate5.py
python3 astra_clifton4/lift5.py
```

The fresh check returned 53 envelope multisets on eight graphs and
zero lifts after 43,845 nodes across the 50 marked envelope lists.

### Fivefold and sixfold

The published snapshot has the lower-bound sources, but the original
`replay56.py` opens two upper-bound JSON files before it starts. Generate
those inputs from the checked supplement in a scratch copy.

```sh
mkdir "$scratch/replay56"
cp "$cube/small/"{replay56.py,enumerate_maximal.cpp,enum5_k5.py,enum5_k6.py,charts6.py,lifts6.cpp} \
  "$scratch/replay56/"
python3 "$paper/verify_constructions.py" --replay56-inputs "$scratch/replay56"
CXX=g++ python3 -B "$scratch/replay56/replay56.py"
```

Use a shell that supports brace expansion. If the compiler reports that
`assert` is undeclared, add `#include <cassert>` to the scratch copy of
`lifts6.cpp`. The replay also needs NumPy and SciPy. A fresh run using the
supplementary inputs regenerated the 2,629 and 223,559 trace catalogues,
34 graph orbits with zero fivefold envelopes, 102 graph orbits yielding 24
sixfold envelopes, and 144 pointed envelopes with zero extensions in
12,091,392 exact search nodes.

### Twenty-twofold and thirty-onefold

This direct replay regenerates the 31-fold high-order cases and checks
both residual searches using Python's standard library and GNU C++17.

```sh
CXX=g++ python3 -B "$cube/replay31.py"
```

The 22-fold main and independent computations can both be run from the
restored archive below. The restored copy includes the alternate
`quartic22.cpp`, but its driver also expects two files from the pinned
six-dimensional source tree.

```sh
restored="$scratch/seven"
python3 "$proof/update-2026-11-30/restore.py" seven-dimensional --out "$restored"
cp "$cube/extra22/compare.cpp" "$restored/astra_cube6/extra22/"
cp "$cube/lower_relax_independent.cpp" "$restored/astra_cube6/"
CXX=g++ bash "$restored/astra_max_plane/replay_k22.sh"
```

The fresh replays gave the 31-fold totals of 11,234 high-order cases,
10 fourth-order allocations and zero second-order survivors. The 22-fold
replay independently regenerated the same 2,594 high-order cases both ways
after canonicalization. It found four fourth-order allocations and zero
second-order survivors. The 22-fold orbit checker also recovered all
2,035 surplus orbits.

### Eightfold, tenfold, thirteenfold and fifteenfold

- The [eightfold proof and check ledger](
  https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/cube6/astra_cube6/small8proof/PROOF8_ZH.md)
  cover all 681 graph orbits and 1,590 remaining branches. To replace
  the three absent positive controls, make a scratch copy of `small8proof`
  and run `python3 "$paper/verify_constructions.py" --replay8-inputs DIRECTORY`
  with that copy as `DIRECTORY`. The first control adds one noncut to the
  eighteen-plane sevenfold cover. The others are the printed eightfold
  and tenfold constructions. Run the copied `replay8.py --work DIRECTORY`
  with a different empty directory for its output. It needs NumPy, SciPy,
  and the HiGHS C interface. The new controls were checked for all original
  point demands and passed all 588 moment tests. The lower bound in this
  edition uses the archived search.
- The [tenfold proof and stage ledger](
  https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/cube6/astra_cube6/ten/PROOF10_ZH.md)
  identify the sparse and dense cut-graph certificates.
  Run `python3 "$cube/small/five_tight.py" 10 23` for the separate
  five-dimensional lower bound. The fresh run gave 42 surplus orbits,
  227 high-order configurations, 76 degree-four allocations, and zero
  witnesses.
  `ten/replay_ten_all.py` expects the original sibling `astra_max_plane`
  directory and `small/upper-10-26-weight1.json`. The exporter for the
  eightfold replay generates that witness, and the restored archive supplies
  `orbits_n6.csv` and the six-dimensional `k10` directory. The fresh
  `--stage nonunit` run reproduced 23 and 2,351 high-order configurations
  for two and one excluded nonunit families, respectively, and no
  degree-four allocations. The fresh `--stage smallcuts` run reproduced
  the exclusions through nine cuts. The two difficult dense graphs can
  be checked with `chain/replay_graph.py --graph 596 --mask 44474` and
  `chain/replay_graph.py --graph 332 --mask 15799`. Fresh raw trees
  closed both, at 1,036,044 and 1,973,626 nodes. The remaining dense
  branches use the archived run. The dense audit wrappers refer to
  four ledger TSV files absent from the pinned snapshot, while the
  single-graph `--mask` entry accepts any freshly enumerated mask.
- The [13-fold and 15-fold proof records](
  https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/max_plane/derivations/10-general-tools-01.md#item-3a58f2b0404a)
  describe the two surplus and character calculations. Their drivers are
  `astra_max_plane/replay_k13.sh` and `astra_max_plane/replay_k15.sh` in the
  restored tree. The fresh 13-fold replay checked 4,713 surplus orbits,
  found four high-order cases and one fourth-order allocation, and
  found zero second-order survivors. The fresh 15-fold replay checked
  all mixed and pure cases and verified the 38-plane witness. Its driver
  supports `CHECK_OUTPUT_ROOT` for the working files and `CHECK_BOTH_HIGH=1`
  to request a second high-order run.

## Seven-dimensional lower bound

Run the independent standard-library scope and dependency check from the
paper directory.

```sh
python3 verification/verify_graphs.py
```

The included [verification package](verification/README.md) regenerates
the graph counts, checks the 83 registered and 27 separate orbits, and
validates the 19-stage dependency graph, the 68 ordinary graph steps, and
all 214 wedge roots. It includes the original wedge price inputs and the
native replay command manifest. The registry is
[`verification/seven19_registry83_frozen0.tsv`](verification/seven19_registry83_frozen0.tsv).
Its end assertions are historical run records. Native integer replay is
available through the restored archive as in the 22-fold instructions.

The first two positive cut counts can be checked with
`python3 -B astra_max_plane/seven19_walsh.py 1` and the same command with
`2`. The low-cut frequency checks freshly reproduced zero and 21
compatible layer tuples, respectively. The two-cut Walsh filters left
zero. The paper lists the four tuples passing the first Walsh screen
and their degree-four obstructions. The zero-cut case is the scalar
inequality in the paper.

The four-dimensional restriction catalogue and the tight-point ranks can
be checked with `python3 "$cube/small/replay_four_7.py"`. The fresh replay
generated all 1,004 labelled systems by two enumerations and checked all
15,060 tight-point ranks. The five-nonunit boundary at size 16 was also
checked against all 402,600 candidate multisets.

The local source entry regenerates the six-dimensional actual-cut
argument, including the six-cut terminal computations.

```sh
CXX=g++ python3 "$paper/verification/replay_six_cut.py" "$restored" "$scratch/six-actual"
```

With `--through-five`, the replay regenerates the complete catalogue and
both checks of the five-cut endpoint, which give 5,576 codegree arrays,
78 triangle decompositions, and zero covers. The six-dimensional
cut-triangle lifting search uses the archived front-end runs and
closing stages.

The fresh no-wedge computation regenerated 10,176,970,974 labelled
prefixes and 4,271 spectra. The integer terminal test found no feasible
surplus among 114,251 triangle decompositions. The wedge calculation
regenerated 18 spectra and 54 codegree arrays with no triangle
decomposition. This route takes its terminal input directly from the
newly generated spectra. The historical `six18_sevencut_replay.py`
instead expects an `e6-typed.in` checkpoint for a byte comparison that
the pinned snapshot lacks.

Print the chronological native commands for the 68 ordinary graphs and
the intermediate wedge gate using the local manifest.

```sh
python3 "$paper/verification/replay_graphs.py" "$restored" "$scratch/ordinary"
```

Use `--run` to execute the ordinary graph commands after the
lower-dimensional, initial-cut and fifteen five-cut proofs. The
[verification package](verification/README.md) locates those native
recipes in the restored tree. Some historical drivers call `c++` directly
and pass GNU-specific flags. Use a GNU compiler under that command name
and provide NumPy and SciPy.

Two five-dimensional prerequisites were also rerun. The single-lift
checker `five17_no_single_lift_replay.py` verified 384 marked template
orbits and 46,080 labelled sources. The cycle-support checker
`five17_cycle_support_replay.py` verified 3,392 profiles against a
3,410-node proof. Using the archived prerequisite exclusions, the
selected ordinary graph `218400768` was rerun through its terminal
arithmetic, yielding 534 integer price leaves and zero unresolved leaves.
The full 83-graph lower bound in this edition uses the archived exact
branch records and their proof dependencies.
