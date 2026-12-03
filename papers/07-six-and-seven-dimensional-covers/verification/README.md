# Verification for the seven-dimensional lower bound

From the paper directory, run the scope and dependency check with Python 3.10 or newer.
It uses only the standard library and the files included with this paper.

```sh
python3 verification/verify_graphs.py
```

The program enumerates labelled graphs without a triangle or four-cycle, exhausts their
labelled orbit partitions through ten edges, and checks that there is no eleven-edge graph.
The 83 registered graph masks and the 27 separately excluded masks account for all orbits
with three through ten edges. The individual orbit sums are checked against the independent
labelled enumeration. The checker also reconstructs the four six-leaf star quotients
and the marked six-cycle of the last eight-edge graph. It verifies the following
data against the manuscript.

- `seven19_registry83_frozen0.tsv` and `frozen_atlas83.tsv` are literal copies of the native
  registry and atlas. `separate_graphs.tsv` gives the other representatives. The perfect
  matching uses the displayed labels `0–1, 2–3, 4–5, 6–7`, with edges indexed from zero.
- `seven19_proof_dag.json` is the archived 19-stage graph of proof prerequisites.
  `ordinary_order.json` includes the 68 graph masks in order, the frozen closed sets used
  by the enumerated promotion replays, the wedge gate after step 31, the two slices of the
  last eight-edge graph, the two six-edge graphs that use its closure, and the final ten.
  Every explicit frozen dependency must already be closed when used.
- `wedge_roots.tsv` indexes every price root by physical incidence mask and labelled wedge.
  The checker generates all 168 labelled wedges, applies the prior graph and quotient
  obstructions on each of the 30 remaining six- and seven-edge graphs, and identifies
  equivalent wedges under the graph stabilizers. The resulting 214 roots agree with the
  manuscript and with the 214 original price inputs in `wedge_prices.jsonl.gz`. The list has
  one JSON object per line in root order. The listed SHA-256 digests cover the original JSON
  file bytes, excluding the delimiter inserted between records.

These checks establish scope, the order of dependencies, and the correspondence of every
price input to its actual wedge. Terminal integer price verification is the native replay
below. Names in the `complete_evidence` column of the registry refer to historical runs
or source arguments. The quoted end assertions record those runs.

## Native source recipes

`ordinary_recipes.json` gives the 66 native commands, the two analytic steps, and the
intervening wedge command. `archive_provenance.json` records the origin and hashes of the
literal registry, atlas, and DAG. Restore the archive at the revision listed there from the
repository root.

```sh
proof="$PWD/research/open-problems-2026-11"
paper="$PWD/papers/07-six-and-seven-dimensional-covers"
scratch=$(mktemp -d)
archive="$scratch/restored"
python3 "$proof/update-2026-11-30/restore.py" seven-dimensional --out "$archive"
python3 "$paper/verification/verify_graphs.py" --archive-root "$archive"
python3 "$paper/verification/replay_graphs.py" "$archive" "$scratch/ordinary"
```

The archive check verifies the 87 direct paths named by the recipes and hashes the files.
It also compares the bundled wedge inputs byte for byte with the restored price bank.
The recipe command prints exact shell-quoted native invocations in order. Add `--run` to
execute them, or pass one or more ordinary graph masks to select their own replays.
For instance, this is the graph whose terminal arithmetic was rerun for this edition.

```sh
python3 "$paper/verification/replay_graphs.py" "$archive" "$scratch/ordinary" 218400768 --run
```

A selected graph uses the prerequisites in its proof recipe. The full ordinary replay
covers the 68 ordinary graphs and the wedge gate. It is run after the lower-dimensional,
initial-cut and fifteen five-cut proofs. `astra_max_plane/SEVEN19_REPLAY_PHASES_ZH.md` in the
restored source tree gives the native commands for those separate stages. The native
programs use Python, NumPy, SciPy, and a GNU C++17 compiler called `c++`. The numerical
price-generation stages can also use the HiGHS C interface. The independent scope check
works without those native dependencies.

The fifteen five-cut graphs are handled by these native entries in the restored directory.
The last three entries check complementary parts of the two final shapes.

```sh
native="$archive/astra_max_plane"
python3 -B "$native/seven19_five_graph_replay.py" "$scratch/five-first-nine" \
  220201088 218103940 220332032 184549508 44171265 86050816 206569600 219152512 144737280
python3 -B "$native/seven19_p6_complete_replay.py" "$scratch/five-path"
python3 -B "$native/seven19_y221_complete_replay.py" "$scratch/five-y221"
python3 -B "$native/seven19_arm311_complete_replay.py" "$scratch/five-arm311"
python3 -B "$native/seven19_four_arm_complete_replay.py" "$scratch/five-four-arm" --quick
python3 -B "$native/seven19_response_subcover_replay.py" "$scratch/five-shared"
python3 -B "$native/seven19_final_five_replay.py" "$scratch/five-final" --independent
python3 -B "$native/seven19_last_five_integer_replay.py" "$scratch/five-final-high"
```

## Regenerating the six-dimensional actual-cut bound

The local source entry stages only the required archive sources in a fresh directory and
runs the exact lower-dimensional argument. It takes the freshly generated six-cut spectra
as terminal input, so it works without the old `e6-typed.in` comparison file.

```sh
CXX=g++ python3 "$paper/verification/replay_six_cut.py" "$archive" "$scratch/six-actual"
```

For a shorter run, add `--through-five`. The full run generates the 4,271 no-wedge spectra and
18 wedge spectra from the actual traces, then tests both by the native integer terminal.
That full calculation was rerun for this edition. Other native lower-bound, upper-witness,
and reproduction details are in the [paper README](../README.md).
