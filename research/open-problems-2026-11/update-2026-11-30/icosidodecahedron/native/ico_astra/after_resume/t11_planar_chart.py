"""Preliminary all signed planes for t=11,s=2.
Rank bound and separate per-axis true col envelopes only."""
from real_rays import H,P
from native_graph_k5_planar_truecircuits import rec,cir
from collections import Counter
import json
# independent generic cone envelope through 7 shapes; for larger groups leave slack
f=[0,1,2,3,4,5,7,9,30,30]
T=Counter();G=Counter();Q=[]
for k in range(2,12):
 for C in rec(k,11):
  o=[sum(c)for c in C]
  if max(o)>6:continue
  if any(min(x:=sum(C[i][int(i<r)]for i in range(k)if i!=r),11-o[r]-x)<2 for r in range(k)):continue
  p=tuple(sorted(((a*b,a+b)for a,b in C if a*b),reverse=True))
  if len(p)<2 or sum(f[a]for a,b in p)<11:continue
  N=cir(C)
  if N<16:continue
  gp=tuple(a for a,b in p);T[gp]+=1
  G[gp,N]+=1
  if N>=20:T[gp,'left rank7']+=1
  Q.append((N,p,C))
print('t11 planar patterns, separated axes general cap and N>=16',sum(1 for _ in Q),dict(T),flush=True)
print('finer N distribution',dict(G),flush=True)
(P/'t11_planar_charts.json').write_text(json.dumps(Q,separators=(',',':'))+'\n')
