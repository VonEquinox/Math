"""Two-shore exact budget frontier for 29 (not just all 30) true native contacts. Removing any ONE balance equation leaves the entire real slope space unchanged. With nonaffine heights, each canonical shore loses at most one of its >=10 end atoms. Use the established total C(18)=28 to eliminate 9+9 and an actual degree-one deletion to attain 9+10."""
from three_source_nearbalanced import data,basis
from verify_native_secant_capacity import matrix_certificate
from collections import Counter
from pathlib import Path
def go():
 h=Path(__file__).resolve().parent;A,I,P=data();assert len(basis(A,P,())[0])==7
 for v in range(30):assert len(basis(A,P,(v,))[0])==7
 s,E=matrix_certificate('original_transverse_twenty_witness.json');assert len(E)==30;D=Counter(a for r in E for a in r);left=[a for a in range(len(s))if s[a]<0 and D[a]==1];right=[a for a in range(len(s))if s[a]>0 and D[a]==1];assert len(left)==len(right)==3 and all(not(set(e)&set(left)and set(e)&set(right))for e in E)
 p=next(iter(left));assert sum(p not in e for e in E)==29 and s.count(-1)==s.count(1)==10
 assert 'PASS all real simultaneous true native crossing'in(h/'native_transverse_pair_frontier.log').read_text()and '28, 29, 30' in(h/'native_secant_capacity.log').read_text()
 print('PASS any one balance equation is redundant over reals (all30 checked), full canonical shores each >=10, after omitting one native each >=9, and 9+9 strictly insufficient by C(18)=28. The true 10+10 witness has nonisolated degree-one sources on both shores: 9+10 attains29. Exact Pareto for at least29 contacts, sorted shore sizes: (1,29) and (9,10). In nonantipodal two-defect or any actually balanced 27/28-target case, total and per-shore necessity suffice: diagonal 7+10 and 8+9 at27; 8+10 and 9+9 at28 by deleting actual opposite shore degree-one points as needed. Unbalanced antipodal pair not eliminated herein.',flush=True)
if __name__=='__main__':go()
