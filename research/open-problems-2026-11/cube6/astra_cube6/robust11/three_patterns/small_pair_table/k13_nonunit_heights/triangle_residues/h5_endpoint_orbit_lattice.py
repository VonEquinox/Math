from h5_dilate_endpoint import *
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
from math import lcm
for nm,G in groups:
 if nm=='identity':continue
 pool=set(R);C=[]
 while pool:
  r=min(pool);o={tuple(r[g[i]]for i in I)for g in G};pool-=o;C.append([sum(true(t,r)for r in o)for t in S])
 mat=np.array(C,dtype=int).T;vs={};rr=[]
 for j in range(63):
  k=tuple(mat[j]);
  if k not in vs:rr.append(j);vs[k]=D[j]
  else:assert D[j]==vs[k]
 A=Matrix(mat[rr].tolist());H=hermite_normal_form(A);assert H.rows==H.cols==len(rr);b=Matrix([D[j]for j in rr]);q=H.inv()*b;mul=lcm(*(int(u.q)for u in q));assert (H*q)==b
 print('PASS',nm,'group order',len(G),'independent orbit coordinates',H.rows,'signed minimum actual scale',2*mul,'rank proof normalized by minimum integral target d=2',flush=True)
