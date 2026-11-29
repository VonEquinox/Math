"""Max 5 applies without singleton tightness: with high counters a=3,b=0,c=1,e=0 there are exactly 12 marked singleton-surplus strata across h>=6."""
from itertools import permutations,combinations_with_replacement as cw
from pathlib import Path
import json
p=Path(__file__).resolve().parent;K=p.parent;X=K/'k13m32';J=json.loads((X/'all.json').read_text());mats=[aa+bb for aa in permutations(range(2))for bb in permutations(range(2,7))]
a={};total=[0]*6
for h in (6,7,8):
 for ns in range(9-h):
  for ss in cw(range(7),ns):
   if ss!=min(tuple(sorted(g[i]for i in ss))for g in mats):continue
   key=h,ss,8-h-ns,19-8*ns;a[key]=False
for i,(cf,b5,b41,c32,n22,P,T,h,G,R,l,ss)in enumerate(J):
 if h<6 or R[0]or(b5,b41,c32,n22)!=(3,0,1,0):continue
 key=h,tuple(ss),P,T;assert key in a and not a[key];a[key]=True
 rr=json.loads((X/f'{i}.done').read_text());U=rr[5];z=rr[6].split();assert U[:5]==[h,4,0,P,T]and rr[:5]==[i,cf,R,ss,l]and z[:7]==['COMPLETE',str(h),'range','0',str(U[-1]),'labels',str(U[-2])]and z[-3:]==['native','systems','zero']and len(rr[7])==64
 vals=[U[-1],U[-2]]+[int(z[z.index(s)+1])for s in ['marks','upper','terminal','nodes']];total=[a0+b for a0,b in zip(total,vals)]
assert all(a.values())and len(a)==12;print('PASS counts<5>=3,<41>=0,<32>=1,<221>=0 alone (any 311,2111,cut); all 12 true marked singleton-excess strata h6..8, including singleton slack 1,2. High/labels/marks/upper/final/nodes totals',total)
