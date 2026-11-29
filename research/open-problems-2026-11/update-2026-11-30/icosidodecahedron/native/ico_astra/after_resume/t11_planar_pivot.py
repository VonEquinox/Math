"""An origin slot in just one true nonnegative circuit is pivotable into
a fully calibrated one at unchanged width and residual rank."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import json
P=Path(__file__).resolve().parent
def circs(C):
 t=[(i,s)for i,(a,b)in enumerate(C)for s,m in [(1,a),(-1,b)]for _ in range(m)]
 e=[(i,j)for i,j in combinations(range(len(t)),2)if t[i][0]==t[j][0]and t[i][1]!=t[j][1]]
 e+=[(i,j,k)for i,j,k in combinations(range(len(t)),3)if t[i][0]<t[j][0]<t[k][0]and t[i][1]==t[k][1]!=t[j][1]]
 return t,e
Q=json.loads((P/'t11_rank2_after_q16_198.json').read_text())
C=Counter();R=[];D=[]
for n,a,z in Q:
 t,e=circs(z);assert len(t)==11 and len(e)==n
 f=[sum(i in p for p in e)for i in range(11)]
 C[tuple(a),n,min(f)]+=1
 if min(f)<2:
  D.append((n,a,z,min(f),[i for i,x in enumerate(f)if x<2]))
 else:R.append((n,a,z,f))
print('rigorous pivot chart counts',dict(C),'excluded',len(D),'left',len(R),flush=True)
(P/'t11_rank2_after_calibrating_pivot.json').write_text(json.dumps(R,separators=(',',':'))+'\n')
(P/'t11_rank2_pivot_excluded.json').write_text(json.dumps(D,separators=(',',':'))+'\n')
