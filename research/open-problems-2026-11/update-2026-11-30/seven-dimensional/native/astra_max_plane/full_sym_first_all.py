from math import lcm,comb,factorial,prod
from functools import cache
from collections import Counter
from full_sym_period import parts
import sys
def go(N,K=None):
 if K is None:K=lcm(*(t*(N-t)for t in range(1,N)))
 y=tuple(K//(t*(N-t))for t in range(1,N//2+1));vs=[]
 for b in parts(N-2):
  bb=list(b)+[0]*(N-len(b));cc=[1-i for i in bb];h=Counter(cc);M=factorial(N)//prod(factorial(v)for v in h.values());D={(0,0):1}
  for a in cc:
   D2=dict(D)
   for (i,x),z in D.items():
    if i+1<=N//2:D2[i+1,x+a]=D2.get((i+1,x+a),0)+z
   D=D2
  v=tuple(M*D.get((s,1),0)//(s*(N-s)*comb(N,s))for s in range(1,N//2+1));assert all(M*D.get((s,1),0)%(s*(N-s)*comb(N,s))==0 for s in range(1,N//2+1))
  if all(z<=Y for z,Y in zip(v,y)):vs.append((v,b))
 print('eligible',N,K,len(vs),'of',len(list(parts(N-2))),flush=True)
 from scipy.optimize import milp,LinearConstraint,Bounds
 import numpy as np
 A=np.array([v for v,b in vs],dtype='int64').T
 r=milp(np.zeros(len(vs)),integrality=np.ones(len(vs)),bounds=Bounds(0,np.array([min(yk//int(h)for h,yk in zip(v,y)if h)for v,b in vs])),constraints=LinearConstraint(A,y,y),options={'time_limit':10,'mip_rel_gap':0})
 print('result',r.status,r.x is not None)
 if r.x is not None:
  X=np.rint(r.x).astype('int64');assert np.all(A@X==y);print([(b,int(j)) for (_,b),j in zip(vs,X)if j])
if __name__=='__main__':go(*map(int,sys.argv[1:]))
