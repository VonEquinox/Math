"""All real rank-two quotient sign charts with z original slots in L;
threshold z+positive circuits>=12 from independently proved rank2 obstruction."""
from itertools import combinations
from collections import Counter,defaultdict
import json
def words(left,cap):
 if not left:
  yield ();return
 for k in range(1,min(cap,left)+1):
  for v in range(k+1):
   for tail in words(left-k,cap):yield ((v,k-v),)+tail
def side(A):
 return all(min(sum(p if j>i else q for j,(p,q)in enumerate(A)if j!=i),sum(q if j>i else p for j,(p,q)in enumerate(A)if j!=i))>=2 for i in range(len(A)))
def num(A):
 p=sum(a*b for a,b in A)
 t=sum(a*d*e+b*c*f for (a,b),(c,d),(e,f)in combinations(A,3))
 return p,t
O={}
for z in range(2,6):
 k=11-z;E=Counter();F=Counter()
 Ex=defaultdict(Counter)
 for A in words(k,k-4):
  if not side(A):continue
  p,t=num(A);E[p,t]+=1
  if z+p+t>=12:F[p,t]+=1
  else:Ex[tuple(sorted(a+b for a,b in A))][p,t]+=1
 print('z',z,'outside',k,'strict-side charts',sum(E.values()),'compression impossible now rejected',sum(E.values())-sum(F.values()),'remaining',sum(F.values()),flush=True)
 print('sparse compressible axis multiplicity and circuits',[(s,dict(sorted(v.items())))for s,v in sorted(Ex.items())],flush=True)
 O[z]={'excluded':[(s,[[p,t,n]for (p,t),n in sorted(v.items())])for s,v in sorted(Ex.items())],'remaining':[[p,t,n]for (p,t),n in sorted(F.items())]}
open('t11_s4_quotient_budget_census.json','w').write(json.dumps(O,separators=(',',':'))+'\n')
