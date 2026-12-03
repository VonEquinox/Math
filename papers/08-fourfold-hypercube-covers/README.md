# Fourfold hyperplane covers of the Boolean cube in dimensions six to ten

The article determines \(f(n,4)=n+6\) for \(6\le n\le10\). A cover is a multiset of real affine hyperplanes avoiding the origin. The result uses an explicit \(n+6\)-plane construction and exact arithmetic or finite computations to rule out \(n+5\) planes. The eleven-dimensional value remains 16 or 17, and the eventual Clifton–Huang formula remains open.

## Build the paper

Run `pdflatex -halt-on-error main.tex` twice in this directory. The source uses standard LaTeX packages and embeds its bibliography.

## Restore the proof sources and data

The article's hyperlinks pin all computational inputs to commit `85be6839926e0b1eec27618f212fba5f1f9d1f49` of `VonEquinox/Math`. In a checkout of that revision, run the following from the repository root.

```sh
python3 research/open-problems-2026-11/clifton4/portal/restore.py \
  --out /tmp/clifton4-replay
cd /tmp/clifton4-replay
```

This restores 3,169 files totaling 45,070,817 bytes and checks tree SHA-256 `56932ebd4782040af1f52d1c1bc8d818b46cd92e0bd908f1d59804895ab91a45`. Replays below use Python 3.10 or newer and a C++17 compiler. Scripts that compile their own binaries expect GNU `g++` on `PATH`. The six-dimensional envelope search also uses NumPy and SciPy. Branches after dimension six can involve substantial computation.

## Dimension six

These commands regenerate the maximal trace catalogs, check the Fourier restrictions against the supplied independent orbit table, and replay the envelope and lift searches.

```sh
scratch=$(mktemp -d)
export CLIFTON5_CATALOG="$scratch/planes5.txt"
export CLIFTON6_CATALOG="$scratch/planes6.txt"
export CLIFTON_OUTPUT="$scratch/results"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
g++ -std=c++17 -O2 astra_clifton4/real_types.cpp -o "$scratch/gen"
"$scratch/gen" 5 "$CLIFTON5_CATALOG" > "$scratch/orbits5.tsv"
"$scratch/gen" 6 "$CLIFTON6_CATALOG" > "$scratch/orbits6.tsv"
python3 astra_cube6/small/verify_no_cut.py
python3 astra_clifton4/enumerate5.py
python3 astra_clifton4/lift5.py
```

The catalog sizes are 2,629 and 223,559. A fresh replay with GNU C++ 16 and Python 3.13 regenerated the same 53 envelope multisets as the archive, across the same eight feasible graphs. It visited 40,289 envelope nodes, compared with the archived 40,281. The LP proposes integer weights, so its suggestions can affect node counts. The fresh extension search visited 43,845 nodes across 50 marked cases and found zero extensions.

[Complete six-dimensional proof and replay](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/native/EXACT_F6_4_ZH.md)

## Dimensions seven to ten

- **Seven dimensions.** `python3 astra_clifton4/verify_one_bad.py` checks all 4,944 parity-check column subsets in the one-even-plane argument. `python3 astra_clifton4/verify_seven_capacity.py` checks the 5,235 trace orbits and the 715 residual layer combinations. Both checks were freshly replayed. `python3 astra_clifton4/replay_f7.py --both --jobs 2 --independent-census` regenerates and tests the odd-code and two-even models with both modular rank tests and a separate capacity enumeration. [Proof, endpoints, and code paths](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/native/EXACT_F7_4_ZH.md)
- **Eight dimensions.** The parity table links the single-plane layer census and the arguments for every even-plane count. The two-even branch uses a linear system for the 224 structure constants and two denominator bits in each of 120 code models, followed by exact symplectic support enumeration. The native proof gives commands for the primary and independent form calculations. [Proof and commands](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/native/EXACT_F8_4_ZH.md)
- **Nine dimensions.** `python3 astra_clifton4/verify_n9_high_endpoint.py` freshly verified rank eight for all 431 supplied high-weight four-divisible denominator candidates. To regenerate these candidates from the Cramer bounds, residue multisets, and integer lifts, run `bash astra_clifton4/replay_n9_high.sh /tmp/clifton9-high`. The regeneration addresses the last six-even capacity estimate. The other denominator counts have their own dependencies in the proof. [Parity branches, data anchor, and replays](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/native/EXACT_F9_4_ZH.md)
- **Ten dimensions.** The native proof partitions the lower bound by even-denominator count and subdivides the eight-even branch by valuation and binary rank. Its terminal scripts include `python3 astra_clifton4/verify_ten_eight_two_raw.py`, `sh astra_clifton4/replay_ten_eight_repeat5.sh /tmp/clifton10-repeat5`, `python3 astra_clifton4/verify_ten_eight_triangle_indep.py`, and `python3 astra_clifton4/verify_eight_double_triangle.py`. The last two were freshly replayed. They check the independent direction-space cases and 150 sets of cubic coefficients with 256 Boolean states, respectively. To evaluate the whole lower bound, follow each branch's prerequisites in addition to running these terminal scripts. [Disjoint branches and source links](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/native/EXACT_F10_4_ZH.md) · [Corrected six-even proof](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/native/SIX_FOUR_SHARED_PAIR_AUDIT_ZH.md)

The paper uses the archived evidence for the larger searches. The restoration hash establishes file integrity. Mathematical validation comes from the completeness reductions and the exact checks described by the branch records. [Frozen proof portal](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/portal/README.md)
