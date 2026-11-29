"""A finite necessary endpoint-marking contraction for t=10,s=3 with no
opposite pairs. Each retained shared endpoint after the actual calibrated
base is removed is a distinct positive triple, and a connected component
of used triple endpoints must fit in ONE actual residual plane. Each
plane has at most 5 genuine positive triples. Retained edges are all
failing targets supplied using only shared shapes; arbitrary other fails
charged to the unused singly-usable shapes in a conservative relaxation."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json
P=Path(__file__).resolve().parent
a=json.loads((P/'rank5_all_real_graphs.json').read_text())
out=Counter();wit={}
for w in [28,26,22,20]:
 for M in range(7,min(12,(100-2*(w-1))*10//39)+1):
  k=M+1;assert k<=13
  for i,(E,meta) in enumerate(a):
   if meta[0][-1]!=w:continue
   d=Counter(x for e in E for x in e);V=list(x for x,n in d.items()if n>=2)
   ac=0;trace=0;passed=False
   def sizes(F,s,b):
    p={v:v for v in s if v!=b};D=set()
    def find(x):
     while p[x]!=x:x=p[x]
     return x
    for x,y in F:
     if x!=b:D.add(x)
     if y!=b:D.add(y)
     if x!=b and y!=b:p[find(x)]=find(y)
    h=Counter(find(v)for v in D)
    return tuple(sorted(h.values(),reverse=True))
   for r in range(1,min(k,len(V))+1):
    for C in combinations(V,r):
     z=set(C);F=[tuple(e)for e in E if set(e)<=z]
     nee=max(0,11-k+r)
     if len(F)<nee:continue
     ac+=1
     # Smaller retained F is a relaxation of additively using more
     # targets: deleting edges can only decrease required component size.
     for J in combinations(F,nee):
      for b in C:
       s=sizes(J,C,b);trace+=1
       if s and max(s)>5:continue
       passed=True;wit.setdefault((w,M),(i,C,J,b,s))
   out[w,M,'graph']+=1;out[w,M,'eligible C']+=ac;out[w,M,'checks']+=trace;out[w,M,'has pass']+=passed
print('no opposite positive pairs; real independent endpoint tests',dict(sorted(out.items())),flush=True)
(P/'t10_rank3_nopair_wit.json').write_text(json.dumps({f'{w}_{m}':v for (w,m),v in wit.items()},separators=(',',':'))+'\n')
