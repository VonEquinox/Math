"""Minimum short budget in t10 rank3 for widths20/22.
Exact physical 8 shapes to exactly 11 failures means a true induced
edge set with 8 shared forms; mark b and enumerate true possible
opposite-pair slots. Require row lines compatible with rank three."""
from real_rays import *
from collections import Counter
from itertools import combinations
import json
A0=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
G0=json.loads((P/'rank5_all_real_graphs.json').read_text())
m={}
for E,meta in G0:
 if meta[0][-1] not in [20,22]:continue
 w=meta[0][-1];D=Counter(x for e in E for x in e);V=[x for x,n in D.items()if n>=2]
 rho=[0]*9
 for k in range(9):
  for X in combinations(V,k):
   X=set(X);j=sum(set(e)<=X for e in E)
   rho[k]=max(rho[k],j)
 assert max(n+8-k for k,n in enumerate(rho[:-1]))<=10 and rho[-1]==11
 m[tuple(map(tuple,E))]=w
out=[];T=Counter()
for w,b,V,E,Z in models((20,22)):
 D=Counter(x for e in E for x in e);J=[x for x,n in D.items()if n>=2]
 for x in combinations(J,8):
  C=set(x);Y=[k for k,e in enumerate(E)if set(e)<=C]
  if len(Y)!=11:continue
  for u in x:
   for k in range(5):
    for J in combinations([v for v in x if v!=u],k):
     K={u,*J};F={j:set()for j in Y}
     for i,j in combinations(Y,2):
      if (set(E[i])&set(E[j]))-K:F[i].add(j);F[j].add(i)
     S=set(Y);gg=[]
     while S:
      q={next(iter(S))};st=list(q)
      for a in st:
       n=F[a]-q;q|=n;st.extend(n)
      gg.append(q);S-=q
     can=len(gg)>=3 and (len(gg)>3 or min(map(len,gg))>=2)
     T[w,k,'total']+=1
     if can:T[w,k,'pass']+=1;out.append((w,k,u,J,sorted(Y),[sorted(s)for s in gg]))
print('minimum seven true shorts, exact exposed 8-shared/11-failure markings',dict(T),flush=True)
(P/'t10_rank3_seven_shorts_candidates.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
