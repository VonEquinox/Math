"""Rebuild every actual orbit via an independent pass (compose permutation closure, not orbit BFS); verify all 1023 points."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import sys,json
I=tuple(range(11))
for s in sys.argv[1:]:
 J=json.loads(Path(s).read_text());G={I};F={I};gens=[tuple(v)for v in J['gens']];assert all(sorted(v)==list(I)for v in gens)
 while F:
  T={tuple(g[j]for j in v)for v in F for g in gens}-G;G.update(T);F=T
 O=Counter();rs=0
 for a,v in J['orbits']:
  assert v==int(v)>0 and len(a)==11 and max(a)<=1 and sum(a)==2 and sum(u!=0 for u in a)>2
  B={tuple(a[i]for i in p)for p in G};assert not(set(O)&B);O.update({u:v for u in B});rs+=1
 assert sum(O.values())==J['m']==7381*(J['k']//2520)and J['k']%2520==0
 vals=[0]*1024
 for a,v in O.items():
  sums=[0]
  for y in a[:10]:sums+=[x+y for x in sums]
  for j,t in enumerate(sums):
   if t==1:vals[j]+=v
 assert vals[0]==0 and min(vals[1:])==max(vals[1:])==J['k'];print(J['name'],len(G),'orbits',rs,'real distinct planes',len(O),'total',sum(O.values()),'coverage',Counter(vals),flush=True)
