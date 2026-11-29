"""All rank-three t=10 residual arrangements with four general-position
five-slot planes. Sign/circulation counts for the six A3 root directions."""
from itertools import combinations,permutations,product
from collections import Counter
V=tuple(range(4));E=tuple(combinations(V,2));f={e:(1 if e in ((0,1),(2,3)) else 2)for e in E}
# Edge labels are opposite zero-coordinate planes in {x0+x1+x2+x3=0}.
ctr=Counter();surv=[]
for x in product(*(range(m+1)for m in f.values())):
 a={}
 for (i,j),z in zip(E,x):a[i,j]=z;a[j,i]=f[i,j]-z
 if any(sum(a[i,j]for i in V for j in V if i!=j and (mask>>i&1) and not(mask>>j&1))<2 for mask in range(1,15)):
  ctr['2-connectivity excluded']+=1;continue
 def cycle(q):
  v=1
  for i,j in zip(q,q[1:]+q[:1]):v*=a[i,j]
  return v
 L=sum(a[i,j]*a[j,i]for i,j in E)
 T=tuple(sum(cycle((p[0],)+c)for c in permutations(p[1:]))for i in V for p in [tuple(j for j in V if j!=i)])
 M=L+sum(T);N=M+sum(cycle((0,)+q)for q in permutations(V[1:]))
 Tlocal=tuple(T[i]+sum(a[j,k]*a[k,j]for j,k in E if i not in (j,k))for i in V)
 ctr['genuine full directions']+=1
 if min(Tlocal)<3:
  ctr['not all four large']+=1;continue
 surv.append((x,N,M,L,Tlocal));ctr[N,M,L,Tlocal]+=1
print(ctr)
print('halfspace admissible/ four large rate',len(surv))
print('nonnegative total >=19', [r for r in surv if r[1]>=19])
