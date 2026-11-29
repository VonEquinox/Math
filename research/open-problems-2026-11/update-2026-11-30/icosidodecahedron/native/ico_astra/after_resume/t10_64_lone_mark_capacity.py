"""All six long calibrated shapes in the last (6,4) planar profile share
the same genuinely uncalibrated lone original source. The exact common
rank-six sign orbit yields sixteen one-per-calibrated-label primitive
marks on distinct real native columns. At least five of these marks
must come from the long shapes for EACH transported sign-compatible
witness, so one lone raw shape must be compatible with five each.
Enumerate genuinely allowed raw masks without declaring them all positive.
"""
from t10_colored_receiver import *
from native_global_balance_joint_exact import S as SS,Gp
from itertools import combinations
from collections import Counter
import json
d=json.loads((H/'nativeGraph/globalBalancedLinearRank6Price.json').read_text())[-1]
q0=tuple(d['q'])
E=[(i,j)for i in range(12)for j in range(30)if SS[j]>>i&1]
J=[j for (i,j),w in zip(E,d['w'])if w==10000000]
assert len(J)==len(set(J))==16
M=sorted({tuple(sorted(cp[j]for j in J))for cp,rp in Gp if all(q0[rp[i]]==q0[i]for i in range(12))or all(q0[rp[i]]==-q0[i]for i in range(12))})
P0=[sum(1<<i for i,v in enumerate(row)if v)for row in A]
def influence(x):return sum(1<<j for j,p in enumerate(P0)if p&x)
def options():
 B={((1<<32)-1)}
 ct=[]
 for j in M:
  C=set()
  for r in B:
   # If a source lies inside r, its actual compatibilities may be more
   # numerous; branch only over enough additional safe raw zero constraints.
   yes=[i for i in j if r&raw[i]==r]
   if len(yes)>=5:C.add(r);continue
   F=[i for i in j if i not in yes]
   for D in combinations(F,5-len(yes)):
    m=r
    for d in D:m&=raw[d]
    if m and influence(m).bit_count()>=11:C.add(m)
  # Any subset of an allowed larger raw mask was already covered; maximal
  # support inflation is used only at this combinatorial layer.
  Z=sorted(C,key=lambda a:(-a.bit_count(),a));B=set()
  for a in Z:
   if not any(q&a==a for q in B):B.add(a)
  ct.append(len(B))
 return B,ct
B,c=options()
co=Counter(influence(m).bit_count()for m in B)
print('true same-functional 16-mark witnesses',len(M),'lone-source surviving plateaus',c,flush=True)
print('capacity of a lone shape to carry nonzero actual original rows',dict(sorted(co.items())),flush=True)
(P/'t10_64_lone_mark_footprints.json').write_text(json.dumps([[m,influence(m)]for m in sorted(B)],separators=(',',':'))+'\n')
