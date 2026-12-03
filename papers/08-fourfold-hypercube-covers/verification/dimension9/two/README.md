# Nine dimensions, two distinct even masks

Run `bash replay.sh` from this directory, using Python 3.10 or later and a C++17 compiler. Set `PYTHON_BIN` or `CXX` to select an executable if needed. The replay builds all binary model and forced-hit data in a temporary directory.

1. `build_models.py` enumerates the twelve check columns up to linear equivalence, then the pairs of type-constant even masks up to the stabilizer and interchange. It tests the cut and rank conditions for the common seven-dimensional section and lists the forced hits for each surviving model.
2. `verify_frames.cpp` enumerates the inverse-symplectic frames and both lift equations. It completes each admissible partial set of labels to an affine basis by checking all possible additional labels in increasing order. At each extension it rejects forbidden cut differences and inconsistent mod-four equations on forced hits.

The expected output has 180 code models, 88 sections, 141,392 section frames, 549,248 lifts, 2,304 admissible partial bases, and zero complete bases. The terminal exclusion uses the mod-four and cut conditions.
