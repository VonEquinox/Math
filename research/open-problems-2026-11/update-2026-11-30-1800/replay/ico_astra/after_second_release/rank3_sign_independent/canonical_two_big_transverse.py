from collections import Counter
from itertools import permutations,product
from pathlib import Path
import json,sys
P=Path(__file__).resolve().parent
def bits(x):
 while x:q=x&-x;x^=q;yield q.bit_length()-1
def canon(M,C,K):
 def key(V,M,C,K):
  x=[0]*10
  for r,i in enumerate(V):x[i]=1<<r
  return (tuple(M[i]for i in V),tuple(sorted(sum(x[i]for i in v)for v in C)),K)
 def go(M,C,K):
  C=tuple(tuple(bits(q))for q in C);raw=list(M)
  while True:
   h=[tuple(sorted(raw[i]for i in v))for v in C];I=[[]for i in range(10)]
   for s,z in zip(C,h):
    for i in s:I[i].append(z)
   tag=[(raw[i],tuple(sorted(I[i])))for i in range(10)]
   ts={v:i for i,v in enumerate(sorted(set(tag)))};y=[ts[v]for v in tag]
   if len(set(y))==len(set(raw)):raw=y;break
   raw=y
  E=[[j for j,k in enumerate(raw)if k==i]for i in sorted(set(raw))]
  return min(key(tuple(j for S in w for j in S),M,C,K)for w in product(*(permutations(e)for e in E)))
 def sw(x):return (x&9)|((x&2)<<1)|((x&4)>>1)
 return min(go(M,C,K),go(tuple(map(sw,M)),C,(K[0],K[2],K[1],K[3])))
U={};ty=Counter()
files=sys.argv[1:] or ['concurrent_two_big_planar_2same.json','concurrent_two_big_planar_2mixed.json','concurrent_two_big_planar_3same.json','concurrent_two_big_planar_3mixed.json','concurrent_two_big_m1_m1fixed.json','concurrent_two_big_m1_m1ext.json']
for f in files:
 for n,M,C,F,sh,name,K in json.loads((P/f).read_text()):
  ty[name,n,tuple(K)]+=1;k=canon(tuple(M),tuple(C),tuple(K))
  U.setdefault(k,set()).add(name)
V=[];print('canonical from',sum(ty.values()),'to',len(U),flush=True)
for (M,C,K),nm in sorted(U.items()):
 F=[]
 for q in C:
  x=15
  for i in bits(q):x&=M[i]
  F.append(x)
 sh=[sum(bool(x>>i&1)for x in F)for i in range(4)]
 V.append((len(C),M,C,F,sh,sorted(nm),K))
print('canonical labelled sizes',dict(sorted(Counter(n for n,*z in V).items())), 'm slices',dict(sorted(Counter(x for q in V for x in set(x[:2]for x in q[-2])).items())),flush=True)
(P/'concurrent_two_big_transverse_profiles.json').write_text(json.dumps(V,separators=(',',':'))+'\n')
