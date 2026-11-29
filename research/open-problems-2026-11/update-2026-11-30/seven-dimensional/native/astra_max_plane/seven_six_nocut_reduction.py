"""Necessary sorted high-profile reductions before attempting the genuine n7,k6=17 feasibility.
No pointwise search here, no global exclusion claim. All operations integral given the full seven-dimensional catalogue."""
from seven_14_profiles import enum,R,qs
from itertools import combinations
from collections import Counter
D,U=enum(6,17)
used={D[i]for i in range(len(D))if any(u[i]for u in U)}
W={t:{}for t in used}
for l in list((R/'seven_augmented_orbits.tsv').open())[1:]:
 den,a,_,_=l.strip().split('\t');a=tuple(map(int,a.split()));den=int(den)
 zz=[0]
 for v in a[:7]:zz+=[x+v for x in zz]
 hit=[s for s in range(1,128)if zz[s]==den];sig=tuple(sum(min(x.bit_count(),8-x.bit_count())==t for x in hit)for t in range(1,5))
 if sig not in used:continue
 top=sum((-1)**s.bit_count()for s in hit)
 vals=[sum((-1)**s.bit_count()for s in hit if ((s>>i)^(s>>j))&1)for i,j in combinations(range(8),2)]
 W[sig].setdefault((top,min(vals),max(vals)),[]).append(a)
from itertools import product
S=[]
for u in U:
 ex=[sum(x*v[j]for x,v in zip(u,D))-6*qs[j]for j in range(4)];po=ex[1]+ex[3];ne=ex[0]+ex[2];target=po-ne-6
 v=[D[i]for i,c in enumerate(u)for _ in range(c)]
 for z in product(*[list(W[q])for q in v]):
  if sum(q[0]for q in z)!=target:continue
  low=sum(q[1]for q in z);high=sum(q[2]for q in z)
  if any(low+q[2]-q[1]>po or high+q[1]-q[2]<-ne for q in z):continue
  S.append((u,ex));break
print('100 quotient-feasible cut-free frequency types; surviving top-Walsh and two-label ranges',len(S),flush=True)
