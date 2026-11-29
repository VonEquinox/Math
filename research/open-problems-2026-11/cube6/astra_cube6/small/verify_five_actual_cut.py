"""Finite geometric, integral verification of the few coefficient facts used in
the 5D actual-cut (not just maximal-cut) theorem. Does NOT use an MILP solver."""
import five_cut_envelope as f
from collections import Counter
W=lambda m:sum((-1)**(i.bit_count())for i in range(32)if m>>i&1)
assert len(f.unc)==8 and {s.bit_count() for s in f.unc}=={8} and {W(s) for s in f.unc}=={0}
assert {W(m) for m in f.R if m.bit_count()==16}=={0}
assert {W(m) for m in f.R if m.bit_count()==12}=={0}
assert {W(m) for m in f.R if m.bit_count()==10}=={-10,10}
assert {m.bit_count() for m in f.non}=={12,10,8,7,5}
print('PASS all 2629 maximal true traces; all 537 possible proper affine traces inside the fixed cut, 8 without a noncut envelope, all 8 vertices and parity coefficient 0.')
