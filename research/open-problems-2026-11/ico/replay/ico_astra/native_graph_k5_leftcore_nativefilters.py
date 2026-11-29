"""Real fixed simple vertex marks force both projected-left source endpoints to vanish on every zero actual coefficient of that Q vertex. The two endpoints must cover all its positive coordinates by themselves (actual K0 cone extreme). If a required new vertex is in one of the missing-apex incident faces, its two actual endpoints also vanish on that face. No row on which a profile is merely allowed is inferred to have a nonzero value."""
import sys,json
from itertools import product,combinations
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
p=Path(__file__).resolve().parent;t=p/'nativeGraph/cal2';Z=json.load((t/'leftCoreProof.json').open());V=Z['vertices'];s=[sum(1<<i for i,x in enumerate(r)if any(F(u)for u in x))for r in V];full=(1<<10)-1;ap=Z['missing'];
for n,m,d,ac in [(2,7,0,1),(3,4,2,1),(3,4,2,2)]:
 a=t/f'leftSmall{n}{m}_{ac}.dat';C=Counter();cc={};sl=[]
 for l in a.open():
  q=l.split();mask=int(q[0]);u,w,*G=map(int,q[2:]);assert u==n and w==m;sup=[full]*(n+m)
  for e,j in enumerate(G):
   if j>=0:sup[e//m]&=s[j];sup[n+e%m]&=s[j]
  if not all(sup):C['projected source forced zero']+=1;continue
  if any(s[j]&~(sup[e//m]|sup[n+e%m])for e,j in enumerate(G)if j>=0):C['native cell zero under both ends']+=1;continue
  C['pre-extra']+=1
  if n==2 and m==7:
   # 11 required Q vertices plus exactly 3 non-Q vertices (both apices impossible independently). All 5 faces at the other apex require some non-Q vertex in them. Nonapex nonsimple target cannot supply >2 faces; a true pair of adjacent facets has an edge with 2 vertices, not just the apex.
   miss=next(j for j in ap if not mask>>j&1);fac=[i for i in range(10)if not s[miss]>>i&1];pairs=[1<<i for i in fac]+[(1<<i)|(1<<j)for i,j in combinations(fac,2)if sum(not(q>>i&1 or q>>j&1)for q in s)>=2];fm=sum(1<<i for i in fac);extra=[e for e,j in enumerate(G)if j<0];assert len(extra)==3;
   for a0 in product(pairs,repeat=3):
    if a0[0]|a0[1]|a0[2]!=fm:continue
    sp=sup.copy()
    for e,f in zip(extra,a0):sp[e//m]&=~f;sp[n+e%m]&=~f
    if not all(sp)or any(s[j]&~(sp[e//m]|sp[n+e%m])for e,j in enumerate(G)if j>=0):continue
    sl.append((mask,G,sp,a0));break
   else:C['no three honest omitted-apex face contacts']+=1;continue
  else:sl.append((mask,G,sup,[]))
  C['left after marker']+=1
 print(n,m,d,ac,dict(C),flush=True);(t/f'leftNative{n}{m}_{ac}.json').write_text(json.dumps(sl,separators=(',',':')))
