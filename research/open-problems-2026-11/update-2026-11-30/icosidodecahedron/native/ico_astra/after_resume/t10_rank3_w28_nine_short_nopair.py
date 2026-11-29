"""Rank-three width28 with exactly nine short circuits and no opposite
pair should form a short-endpoint core of at most 10 nodes. Count all
real 11 failures, check residual-line gluing instead of merely counts."""
from itertools import combinations
from pathlib import Path
from collections import Counter
import os,json
P=Path(__file__).resolve().parent
H=Path(os.getenv('ICO_BASE',str(P.parent.parent/'verified_math_archive/research/open-problems-2026-11/ico/replay/ico_astra'))).resolve()
E0=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
F=Counter();rr=[]
for im,(E,meta) in enumerate(json.loads((P/'rank5_all_real_graphs.json').read_text())):
 if meta[0][-1]!=28:continue
 deg=Counter(v for e in E for v in e);V=[v for v in deg if deg[v]>=2]
 for r in range(1,min(10,len(V))+1):
  for X in combinations(V,r):
   A=set(X);L=[j for j,e in enumerate(E)if set(e)<=A]
   if len(L)<r+1:continue
   for D in combinations(L,r+1):
    for b in X:
     Q={j:[]for j in D}
     for i,j in combinations(D,2):
      if (set(E[i])&set(E[j]))-{b}:Q[i].append(j);Q[j].append(i)
     rem=set(D);sizes=[];sh=[];mm=[]
     while rem:
      T={next(iter(rem))};q=list(T)
      for j in q:
       u=set(Q[j])-T;T|=u;q.extend(u)
      rem-=T;sizes.append(len(T));m={v for j in T for v in E[j]}-{b};sh.append(len(m));mm.append(sorted(T))
     if max(sh)>5:continue
     assert r==10 and len(L)==11 # surviving maximal coverage itself is tight
     # Each of the unused singleton shapes adds at most one additional
     # actual failed line independent of these glued true short triples.
     k=10-r
     F[r,len(sizes),k]+=1
     if len(sizes)+k<3:continue
     if len(sizes)+k==3 and (min(sizes)==1 or k):continue
     rr.append((im,b,D,mm))
print('width28 nine short, no 2-circuit, real failure row glue necessary',dict(F),'survive',len(rr),flush=True)
(P/'t10_rank3_w28_nine_short_nopair.json').write_text(json.dumps(rr,separators=(',',':'))+'\n')
