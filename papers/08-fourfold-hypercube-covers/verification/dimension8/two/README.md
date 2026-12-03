# Dimension eight with two even denominators

From the paper directory, run both exact searches with Python 3.10 or newer and GCC or Clang with C++17 support.

```sh
python3 verification/dimension8/two/replay.py --jobs 4
```

Use `--compiler g++-16` to select a particular compiler. Use `--method primary` or `--method independent` to run one search. The launcher creates the 120 binary models and all numerical inputs in a fresh directory. Add `--output-dir PATH` to retain the generated inputs and one log for each model.

## Common binary model generation

`eight_two_bad_models.py` enumerates the eleven nonzero parity-check columns up to the action of \(\mathrm{GL}(3,2)\). For each remaining multiplicity pattern it enumerates the two even-row parity forms, using the stabilizer and interchange of the even rows. It constructs every nonzero parameter word and derives the sets of points with exactly four eligible planes. This gives 120 models, including 11 with equal even-row masks.

## Primary search

- `eight_two_init.py` eliminates the row-local linear forms from the modulo-four equations on the tight sets. `eight_two_fullforms.py` and `eight_two_form_projection.py` recover the two alternating forms on the kernels of the even masks. Each model requires both even denominators to be two modulo four. The two sorted ranks are \((4,4)\), \((4,6)\), and \((6,6)\) in 17, 30, and 73 models, respectively.
- `eight_two_tetra.cpp` computes the translated four-label supports eligible for the area cap of 96 by testing their signs on all tight points. `eight_two_double_symplectic.cpp` takes the model, the four-label table, and the alternating forms. It roots the basis at a label in the larger odd support, enumerates symplectic cliques and their lifts, and extends them to full physical bases. The per-row modulo-four and support tests also check the second alternating form.
- The 6,897,120 rooted bases passing those tests include 6,887,008 in equal-mask models and 10,112 in unequal-mask models. No basis has a total trace-size upper bound of at least \(4\cdot255=1020\).

## Independent search

- `verify_two_form_independent.py` starts from the tight sets and uses all 328 unknowns with high-pivot elimination. When both searches run, the launcher compares their 240 alternating forms after changing kernel bases.
- `eight_two_union_verify.cpp` generates each even row's physical support and joins the supports at a common reference label before completing the basis. It tests the full modulo-four carry against the table of linear evaluations and computes candidate area-96 sign assignments directly. The different restriction on the reference label changes the rooted count in unequal-mask models.
- The search visits 189,750 compatible support joins and 6,895,841 rooted bases, including the same 6,887,008 in equal-mask models. The number with total trace-size upper bound at least 1020 is zero.
