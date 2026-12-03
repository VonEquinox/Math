# Reproducing the regular polygon rank computations

The paper proves nonnegative rank 10 for the regular polygons of sizes 25–32, 11 for sizes 37–48, and 12 for sizes 58–64. The reflection identities in Section 2 prove the upper bounds. The lower bounds use the finite combinatorial and exact arithmetic checks in the appendices.

## Prepare the certificate data

Run the commands below from the root of the Math checkout. With a source-only distribution, supply the path to `replay.py` and the directory containing the certificate assets. Keep all parts of a split ZIP in the same directory. The launcher in `replay.py` lists the ten inputs and their SHA-256 digests. It reconstructs the split ZIPs, verifies every digest, extracts the code and certificate data in dependency order, checks the shared five-layer template inventory, and compares the labelled predecessor lists used for 58 and 60. [Certificate assets](https://github.com/VonEquinox/Math/tree/main/artifacts)

Use little-endian Linux with `sh`, a C++17 compiler, Python 3.10 or newer, gzip, xz, and GNU core utilities. The original scripts call commands named `c++`, `g++`, `python`, and `python3`. Install NumPy and SymPy in the selected Python environment. Some optional reconstructions require substantial temporary disk space and runtime.

```sh
script=papers/06-regular-polygon-ranks/replay.py
python3 "$script" replay/paper06 --prepare artifacts
python3 "$script" replay/paper06 --run 25-32
python3 "$script" replay/paper06 --run 37-48 --depth reconstruct
python3 "$script" replay/paper06 --run width-ten
python3 "$script" replay/paper06 --run 58
python3 "$script" replay/paper06 --run 59
python3 "$script" replay/paper06 --run 60 --depth reconstruct
python3 "$script" replay/paper06 --run 61-64 --depth reconstruct
```

Use a fresh or empty directory for `--prepare`. The generated stage logs go under `replay/paper06/logs/`. The default depth is `terminal`. The selected scripts are required to succeed and check their expected results before the launcher reports a pass.

| `--run` | Scope |
| --- | --- |
| `25-32` | Recomputes both integer/Gale type inventories, regenerates the quotient sweeps and joins, and checks every 25/26 terminal against its precise slack inequalities. The input witnesses are checked against the published classification counts. |
| `37-48` | Checks the nine-vertex deletion bound and the relaxed sign joins for the 37-corner obstruction. `--depth reconstruct` also regenerates the pointed fillings, their relabeling classes, their exact link tests, and the local contraction screens. |
| `width-ten` | Rebuilds the five width-ten geometry layers shared by the marked-grid proofs. This entry runs the larger geometry driver, including its associated grid checks. |
| `58` | Verifies the free-mark cap, local marked exclusions, the 75- and 77-facet incidence covers, and the last 76-facet obstruction. The table below gives the source boundary of each stage. |
| `59` | Regenerates the marked angular systems from the width-ten layers and checks all 15,840 full masks and their equations. |
| `60` | Rebuilds the 51-seed predecessor cover and the 75,962-state common-mask join from the list of permitted high figures. `--depth reconstruct` also recomputes the 34-mark cap and the proper-polar tests that produce that list. |
| `61-64` | Verifies the marked terminal contradictions at 34 and 35 marks. `--depth reconstruct` checks the 34-mark input against the five geometry layers and regenerates the even-grid chord tables. |

Each stage supports `--only` followed by the wrapper name without `.sh`. The command below reruns the final 76-facet obstruction from the intermediate data.

```sh
python3 "$script" replay/paper06 --run 58 --only r9_general_s58_e1
```

## The 58-gon computations

| Wrapper basename | Terminal input and checks | Additional reconstruction |
| --- | --- | --- |
| `r8_general_s58_free32` | Checks all 35,231 full support masks at 33 marks. | Regenerates the masks from the five width-ten cycle layers and the exact chord tables. |
| `r8_general_s58_min61`, `r8_general_s58_f34K32`, `r8_general_s58_nocross` | Replays the low-facet mark counts and the independent exclusion of the 32-facet crosspolytopal figure. The 32-facet noncrosspolytopal test at 32 marks uses the 896 preliminary geometric traces. | The same checks run at both depths. |
| `r8_general_s58_min67`, `r8_general_s58_min70` | Checks the remaining 36- and 38-facet exclusions, retaining the original sources where the final contradiction uses their marked incidences. | Regenerates the relevant pointed figure catalogues and source selectors. |
| `r8_general_s58_after71` | Regenerates the pointed 36- and 38-facet catalogues, checks incidences with the supplied marked-star data, and derives the 77-type triangle-of-missing-edges list and its exact mark exclusion. | The same checks run at both depths. |
| `r9_general_s58_min76` | Checks all ten batches of full support masks for 40-facet figures with 32 marks. | Regenerates the 40-facet figure cover and the marked support batches. |
| `r8_general_s58_f75` | Checks the 9,285-shape cover of the 989,927 endpoint pairs and excludes all 37 remaining metric masks. | Regenerates both the visibility endpoint pairs and the marked data for the cover. |
| `r9_general_s58_f77` | Checks the 42,099-type atlas, all 463,089 local incidence bijections, the 5,189-type cover, and the 78 remaining metric masks. | Regenerates the marked cases for the 5,189 selected shapes. With `--coordinates`, it also checks the atlas against the published exact realizations. |
| `r9_general_s58_e1` | Checks all 369,490 eight-figure obligations and excludes the 622 newly required metric masks. It recomputes the 58-grid chord table. | Regenerates the 37 sign tables, their visibility cuts, the eight-figure obligations, and the marked support data for the 3,916 additionally selected types. |

To rederive the 77-facet atlas from rational coordinates, supply [Firsching's realization data](https://github.com/mo271/polytope-data/releases/download/v1.0/neighborly11_6inscribed.txt.xz) and install GMP development headers and libraries. The coordinate replay checks that file's SHA-256 and compares the exact facet and incidence lists against the distributed tables.

```sh
python3 "$script" replay/paper06 --run 58 --depth reconstruct \
  --only r9_general_s58_f77 --coordinates /absolute/path/neighborly11_6inscribed.txt.xz
```

Several original wrappers also verify the upper-bound slack identities. On macOS those wrappers can require a compiler command that supplies `-include cassert` and GNU-compatible `wc` and `sha256sum` commands on `PATH`.
