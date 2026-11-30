"""Two first-layer implementations give identical literal shape-role families."""
from pathlib import Path
from collections import Counter
P=Path(__file__).resolve().parent
def rows(s):return [tuple(map(int,l.split()))for l in(P/s).open()]
A=rows('t10_four_singleton_w20_saturated_candidates.dat')
B=rows('t10_four_singleton_w20_w22_joint_candidates.dat')
C=rows('verify_t10_four_singleton_first_hall_candidates.dat')
L19={tuple(t[:6])for t in A};R19={tuple(t[4:10])for t in C if t[2]==19}
assert len(L19)==740 and L19==R19
L21={(t[0]+1,*t[5:10])for t in B};R21={(t[0],*t[5:10])for t in C if t[2]==21}
assert len(L21)==1076 and L21==R21
assert len(C)==1816 and Counter(t[2]for t in C)=={19:740,21:1076}
assert not rows('t10_four_singleton_all_exact_deep_candidates.dat')
assert not rows('verify_t10_four_singleton_all_exact_reverse_candidates.dat')
print('PASS literal first Hall families exactly coincide 740+1076; both whole raw-domain continuations zero')
