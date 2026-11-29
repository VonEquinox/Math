'''Constructive small-alphabet HWW search. Re-check exact all original points for any hit; infeasible or expired optimizer is not a global proof.'''
import itertools as it, math,sys,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csc_matrix
from collections import Counter
n=5;m=int(sys.argv[1]) if len(sys.argv)>1 else 3; seconds=int(sys.argv[2]) if len(sys.argv)>2 else 180
levels=int(sys.argv[3]) if len(sys.argv)>3 else 2
sets={1:[(2,(0,1,2))],2:[(2,(-2,-1,0,1,2))],3:[(2,(-2,-1,0,1,2,3,4)),(3,(-3,0,1,2,3))],4:[(2,(-2,-1,0,1,2)),(3,(-3,-1,0,1,2,3)),(4,(-4,0,1,2,3,4))]}[levels]
V=np.array([v for v in it.product(range(3),repeat=n) if any(v) and all(v[i]<=v[i+1] for i in range(m-1))],dtype=np.int16)
cols=[]; keys=[]; costs=[];seen={}
for den,coeffs in sets:
 for head in it.combinations_with_replacement(coeffs,m):
  perm=set(it.permutations(head));cost=len(perm)
  for tail in it.product(coeffs,repeat=n-m):
   fr=(den,head,tail); rows=np.array([row+tail for row in perm]); hits=(V@rows.T==den).sum(axis=1).astype(np.uint8);h=hits.tobytes()
   if h in seen and costs[seen[h]]<=cost:continue
   seen[h]=len(keys);keys.append(fr);cols.append(hits);costs.append(cost)
A=np.array(cols).T;w=np.array(costs);jids=sorted(seen.values());A=A[:,jids];w=w[jids];keys=[keys[j] for j in jids]
if len(w)<7000:
 keep=[]
 for j in range(A.shape[1]):
  ids=np.where(w<=w[j])[0];u=ids[np.all(A[:,ids]>=A[:,j,None],axis=0)]
  if not any(i!=j and (w[i]<w[j] or any(A[:,i]>A[:,j])) for i in u):keep.append(j)
 A=A[:,keep]; w=w[keep];keys=[keys[i] for i in keep]
print('n,m,levels,pools,reps',n,m,levels,len(w),len(V),flush=True)
res=milp(w,integrality=np.ones(len(w)),bounds=Bounds(np.zeros(len(w)),np.minimum(3,15//w)),constraints=[LinearConstraint(csc_matrix(A),np.full(len(V),3),np.full(len(V),np.inf)),LinearConstraint(w,-np.inf,15)],options={'time_limit':seconds,'mip_rel_gap':0,'disp':False})
print(res.message,flush=True)
if res.x is not None:
 x=np.rint(res.x).astype(int); size=w@x; assert size<=15 and min(A@x)>=3; rows=[]
 for i,v in enumerate(x):
  if not v:continue
  den,head,tail=keys[i];print(den,head,tail,v,flush=True)
  for per in set(it.permutations(head)):rows.extend([(den,per+tail)]*int(v))
 count=Counter(sum(sum(a*b for a,b in zip(r,v))==D for D,r in rows) for v in it.product(range(3),repeat=n) if any(v));assert min(count)>=3 and len(rows)==size;print('Verified',count)
