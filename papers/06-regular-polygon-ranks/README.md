# Reproducing the regular polygon rank computations

The manuscript gives the geometric and algebraic reductions. The exact lower bounds use the original facet catalogues, marked support data, and finite checkers pinned to [`85be6839926e0b1eec27618f212fba5f1f9d1f49`](https://github.com/VonEquinox/Math/tree/85be6839926e0b1eec27618f212fba5f1f9d1f49). The [result index](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/docs/RESULTS_ZH.md) gives the current claim table. In particular, use the universal 37-corner argument in the master archive for \(37\le n\le48\). Some older notes also claim exact values for \(33\le n\le36\). Those values and their separate support-cover audit are outside this manuscript. The large later November 27 snapshot discussed in the repository is unnecessary for the replay paths below.

## Prepare the published archives

Run the following from the root of a checkout containing the pinned artifacts. For a portable replay use little-endian Linux, a C++17 compiler, Python 3.10 or newer, `unzip`, `gzip`, `xz` and GNU core utilities. Several original wrappers call `g++`, `c++` or `python` directly, so make those commands available. Install NumPy and SymPy in the Python environment used by the full \(25\)–\(32\) replay. Some full rebuilds generate large intermediate catalogues.

```sh
python3 verify_artifacts.py
mkdir -p replay/paper06
for specification in \
  25-48:regular-polygons-25-48-exact-certificate.zip \
  59:regular-polygon-59-and-49-free-standalone.zip \
  60:regular-polygon-60-exact-certificate.zip \
  61-64:regular-polygons-61-64-exact-certificate.zip
do
  directory=${specification%%:*}
  archive=${specification#*:}
  unzip -oq "artifacts/$archive" -d "replay/paper06/$directory"
done
```

`verify_artifacts.py` reconstructs split ZIPs and checks the root SHA-256 manifest, ZIP member CRCs and extraction paths. The geometry and arithmetic checks start with the replay commands below. Each command is relative to the root of its named extracted archive.

| Range or lemma | Replay command | Coverage and dependency |
|---|---|---|
| Known upper bounds on all three ranges | `python3 CODE/literature_exact_fold.py --verify 25 26 27 28 29 30 31 32 37 38 39 40 41 42 43 44 45 46 47 48 58 59 60 61 62 63 64` in `25-48` | Constructs the 27 reflection factorizations and checks all 54,433 identities in an integer polynomial quotient. |
| \(25\)–\(32\) | `sh CODE/r2_replay_exact_25_32.sh` in `25-48` | See `ROUND2_EXACT_25_32.md`. Regenerates the four- and five-dimensional facet catalogues from exact realizations, independently checks the section sweeps and joins, then checks the 25/26 slack terminals. Completeness uses the published class counts 1,142 and 322. |
| Four-dimensional cap of 32 | `sh CODE/r2_general_shadow_replay.sh` in `25-48` | See `ROUND2_GENERAL_SHADOW.md`. Both threshold-24 checks reject each of 262 supplied four-dimensional nine-vertex inputs with at least 25 facets. The two 24-facet controls pass. The manuscript gives the deletion proof from this check. |
| \(37\)–\(48\) | `sh CODE/r3_replay_exact37_48.sh` in `25-48` | See the stronger high-threshold theorem in `R3_S33_GEOMETRY.md`. Regenerates pointed fillings, exact canonicalization, vertex-link screens, and local contractions before the final relaxed sign joins. The zero result in the 38-, 40- and 42-facet strata gives the universal cap of 36. Appending `final` uses the 158,525 frozen residual input types and checks the final relaxed joins and regular upper bounds. |
| \(59\) | `sh CODE/r6_general_s59_replay.sh` in `59` | See `R6_S59.md`. Uses the five width-ten template layers from the master geometry already included in this package. Regenerates the marked angular input and 15,840 support masks, followed by the equations-only local contradictions. |
| \(60\) | `sh CODE/r8_s60_full_replay.sh` in `60` | See `R8_S60_EXACT.md`. Uses the master geometry layers already in the archive. Verifies the 34-mark cap, computes the 33-mark proper-polar exclusions, regenerates the enlarged 51-seed predecessor cover, and checks exact common visibility. The `horizon-only` argument starts from the frozen possible high links and regenerates the seeds and horizon join. |
| \(61\)–\(64\) | `sh CODE/replay_61_64.sh` in `61-64` | See `R5_S61_62.md`, `R5_S63_64.md`, and `R5_EXACT63_64.md`. The default includes the 34- and 35-mark post-census proofs and all four upper bounds. The complete width-ten geometry has its own source in the master archive. |

For the full option at \(61\)–\(64\), copy the five master template files and run the wrapper in the supplemental archive. Comparing the 35-and-up subset with the master independently gives a direct provenance check for the 1,108 inputs at \(63,64\).

```sh
cp replay/paper06/25-48/CERTIFICATES/r4_s33_low{34,36,38}_templates.gz \
   replay/paper06/25-48/CERTIFICATES/r3_geom_{40,42}_templates.gz \
   replay/paper06/61-64/CERTIFICATES/
cd replay/paper06/61-64
sh CODE/replay_61_64.sh full
gzip -dc CERTIFICATES/r5_general_full35raw.txt.gz > full35raw.txt
python3 CODE/r5_general_replay34_cover.py full35raw.txt 35
rm full35raw.txt
```

The brace-expanded `cp` can be run in Bash or Zsh. The source checker receives a temporary uncompressed copy of the 35-mark input and compares the multiset with every sufficiently long row of the five archives. The `full` wrapper also checks the 34-mark input against the master and rebuilds the exact \(62\)- and \(64\)-grid chord tables.

## The \(58\)-gon proof in dependency order

Extract the following six files in this order into a fresh common directory. The later supplements intentionally overlay specific input and source files. Use separate directories for the other polygon sizes.

```sh
for archive in \
  regular-polygons-49-58-and-local-arc-certificates.zip \
  regular-polygon-58-min68-supplement.zip \
  regular-polygon-58-at-least-71-facets.zip \
  regular-polygon-58-after71-structure.zip \
  regular-polygon-58-only76.zip \
  regular-polygon-58-exact-f76.zip
do
  unzip -oq "artifacts/$archive" -d replay/paper06/58
done
cd replay/paper06/58
```

The inputs recur across stages. The five width-ten template layers originate in the `25-48` archive. The 51 predecessor seeds come from the \(60\)-gon horizon argument and include all 37 three-neighborly six-dimensional ten-vertex types of Firsching's Theorem 23(i). The inputs for the three-neighborly eleven-vertex case use the 42,099 types of Theorem 23(ii). The larger figure catalogues are necessary combinatorial covers. They can contain unrealizable complexes.

| Stage | Replay command and source note | Scope |
|---|---|---|
| Mark cap, complete graph and crosspolytope exclusion | `sh CODE/r8_general_s58_free32.sh`, `sh CODE/r8_general_s58_nocross.sh`. See `R8_S58_FREE32.md`, `R8_S58_COMPLETE_GRAPH.md`, `R8_S58_NO_CROSS.md`. | The first checks 35,231 frozen full masks for the width-ten free mark cap. Its `--rebuild` option regenerates the masks from the width-ten cycle layers. The second checks the crosspolytopal vertex-figure exclusion. The paper derives graph completeness from the already verified 32-mark cap and the universal nine-facet bound. |
| Local strata through 38 facets | In order, `sh CODE/r8_general_s58_min67.sh`, `sh CODE/r8_general_s58_min68.sh`, `sh CODE/r8_general_s58_min70.sh`, `sh CODE/r8_general_s58_min71.sh`, and `sh CODE/r8_general_s58_after71.sh`. See the corresponding `R8_S58_*.md` notes. | Supplies the small-figure mark exclusions, the marked-star incidence checks, and the 77-type exclusion for a proper 31-mark, 36-facet figure whose three missing edges form a triangle. The exact check of the final type in the 38-facet, 32-mark list is part of the 70-facet stage. |
| 75-facet endpoint pair | `sh CODE/r8_general_s58_f75.sh`. See `R8_S58_F75_HIGH.md`. | Checks that the selected 9,285 shapes meet every frozen candidate endpoint pair and refutes the 37 surviving metric masks. `--horizon` regenerates the endpoint graph, `--marked` regenerates the marked data, and `--full` runs both reconstructions. |
| Exclude all 40-facet, 32-mark figures | `sh CODE/r9_general_s58_min76.sh`. See `R9_S58_ONLY76.md`. | Runs exact metric checks on a disjoint frozen source ledger. `--upstream` rebuilds the marked systems from 133,881 figure shapes and `--full` additionally regenerates the 40-facet figure catalogue itself. |
| Exclude 77 facets | `sh CODE/r9_general_s58_f77.sh`. See `R8_S58_E0_HITTINGSET.md` and `R9_S58_ONLY76.md`. | Verifies the frozen 42,099-type atlas and its incidence covering, plus all 78 final metric contradictions. `--marked` regenerates the metric input. The optional `--full <upstream-coordinates.xz>` also checks the source coordinates and requires the external file specified in the note and GMP. |
| Exclude the remaining 76 facets | `sh CODE/r9_general_s58_e1.sh`. See `R9_S58_EXACT.md`. | Checks each of 369,490 frozen eight-figure obligations against 9,105 forbidden types, recomputes the 58-grid chord table and final exact contradictions, and verifies the 12-term upper bound. `--horizon` rebuilds the determinant signs, visibility cuts and eight-figure obligations, checking them by full facet-list bijections. `--marked` rebuilds the metric input from the 3,916 added types. `--full` does both. |

For the optional `--rebuild` at the 67-facet stage, the source generator must output the 32-facet stratum as well as the larger ones. If the overlaid `CODE/r3_geom_fill.cpp` still uses `if(nf>=33)`, change it to `if(nf>=32)` in the disposable extraction before running that optional mode. The [repository replay guide](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/docs/REPRODUCIBILITY_ZH.md) documents this correction and the unmodified default terminal mode.

The integer identities verified after canonicalization apply to the complete row and column support masks, including the ignored positions. At stages that restrict the actual marked figure, the oriented source records are retained. Candidate counts measure the input of an exhaustive necessary test, often a relaxation. A surviving angular system alone gives no nonnegative factorization.

## Checks run for this manuscript

- The integer upper-bound script verified all 27 matrices and all 54,433 slack entries. The reconstructed 25–48 master archive passed its pinned SHA-256.
- The full \(25\)–\(32\) wrapper verified both geometry catalogues and the independent pivot and rank-three table joins. The exact slack checks left no survivor for either the 25-gon or the 26-gon. The final line verified rank 10 for the eight sizes given the two published completeness counts.
- Both threshold-24 nine-vertex screens passed. Each rejected the 262 inputs with at least 25 facets and accepted both designated positive controls.
- At \(n=58\), the 75-facet terminal wrapper checked all 989,927 frozen endpoint pairs and refuted all 37 metric masks in two batches of 34 and 3. The 40-facet terminal wrapper closed all ten cohorts using the frozen support inputs. The 77-facet terminal wrapper verified the 42,099-row atlas and 463,089 local incidences, then refuted all 78 metric classes.
- At \(n=58\), the default final script checked the four data digests, all 369,490 eight-figure obligations, and the 622 final metric masks. The two last stages refuted 605 and 17 masks respectively. All 3,364 upper-bound identities passed. This run used the frozen horizon and marked-mask input.
- At \(n=60\), `horizon-only` regenerated the 51-seed cover and reached zero assignments for both the zero- and one-missing-triple cases after 75,962 states. All 3,600 upper-bound identities passed. The metric reductions to the frozen high-link list were outside that run.

The fresh checks above used macOS. For the \(58\)-gon wrappers, the local GNU C++ 16 invocation added `-include cassert`, the local `sha256sum` wrapper passed `-` when the script sent a checksum list on standard input, and the `wc -l` and `wc -c` wrappers trimmed leading whitespace. Those portability adjustments preserve the mathematical inputs and the integer arithmetic. Use the original wrappers on the archived Linux setup for a complete staged replay.
