# Nine dimensions, all odd denominators

Run `./replay.sh` with Python 3.10 or later and a C++17 compiler.
Set `PYTHON_BIN` or `CXX` to select an executable. All generated input and
build files are held in a temporary directory. There are no catalogue,
package, or solver inputs.

The manuscript reduces the all-odd code to the quadratic Boolean code on
four variables shortened at two points, and derives the physical cubic
identity and interpolation coordinates. These scripts regenerate the
remaining finite certificate.

1. `nine_radical_geometry.py` enumerates ten-label type multisets with
   seven or eight occupied types. It tries all 168 linear maps and eight
   translations of the three-bit type space. Each of the six retained
   geometries defines six interpolation anchors and three free labels.
   The generated row contains 81 physical product indices and nine
   basis vectors. `nine_radical_jet.cpp` checks the basis and recomputes
   these products from the physical coordinates before using them.
2. The C++ verifier enumerates the 168 quotient automorphisms and eight
   restrictions of the unknown linear form to the radical. It solves the
   135 cubic tests containing a radical basis vector as binary linear
   equations on nine shear and eighteen translation coefficients. These
   equations are affine linear in the coefficients because the values
   without the fourth code variable contribute in equal pairs. Further
   binary elimination checks all distinct triples of the six other
   basis vectors. Repeated triples satisfy the identity automatically.
3. For each surviving physical map and each sheet, the words of weight
   four that contain the sheet give forced real hits. The corresponding
   augmented sign vectors include a reference coordinate fixed at +1.
   A rank-ten minor modulo three is a nonzero integer minor, making a
   nonzero real normal impossible. Every surviving map is rejected this
   way on at least one sheet.

Only geometry 4 survives the first test. It has 168 consistent
quotient-automorphism/restriction pairs, with rank 18 on 27 bits and
86,016 intermediate shears. The later cubic tests leave 9,216 distinct
maps. Every geometry must have zero real-rank survivors. The executable
checks these totals and exits with an error on malformed input or a
count mismatch.
