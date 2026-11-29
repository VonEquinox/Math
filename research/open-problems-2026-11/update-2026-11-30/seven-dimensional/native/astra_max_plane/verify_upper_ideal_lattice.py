#!/usr/bin/env python3
"""Independent raw incidence modular coranks plus full native Smith through n=5."""
from itertools import combinations
from math import comb,lcm,prod
import numpy as np
from sympy import Matrix,ZZ,primerange
from sympy.matrices.normalforms import smith_normal_form
def modrank(A,p,goal):
 A=A.astype(np.int64,copy=True)%p; rank=0
 for j in range(A.shape[1]):
  if rank==A.shape[0] or rank==goal:break
  ix=np.nonzero(A[rank:,j])[0]
  if not len(ix):continue
  k=rank+ix[0];A[[rank,k]]=A[[k,rank]];row=(A[rank]*pow(int(A[rank,j]),-1,p))%p
  rs=np.nonzero(A[rank+1:,j])[0]+rank+1
  if len(rs): A[rs]=(A[rs]-A[rs,j,None]*row)%p
  rank+=1
 return rank
def run(n):
 for d in range(1,n+1):
  L=lcm(*range(d,n+1));D=L//d;E=lcm(*(comb(t,d) for t in range(d,n+1)));assert E==D
  U=[s for s in range(1<<n) if s.bit_count()>=d]; N=len(U)
  cols=[]
  for T in U:
   vals=np.array([(S&T).bit_count() for S in U]); cols.append(vals==d)
   for i in range(n):
    if not T>>i&1:continue
    bit=np.array([S>>i&1 for S in U])
    for j in range(2,T.bit_count()-d+1):cols.append((vals-j*bit)==d)
  raw=np.unique(np.array(cols),axis=0).T
  if n<=5:
   A=Matrix(raw.astype(int).tolist());smith=smith_normal_form(A,domain=ZZ);ds=[abs(int(smith[i,i])) for i in range(N)]
   assert [j for j in ds if j!=1]==([D] if D>1 else [])
  # Explicit row-wise boolean Möbius reduction; all difficult rows for p are the coordinates whose B diagonal vanishes mod p.
  M=raw.astype('int16');ids={v:i for i,v in enumerate(U)}
  for j in range(n):
   for S in U:
    if S>>j&1 and (S^(1<<j)) in ids:M[ids[S]]-=M[ids[S^1<<j]]
  for p in list(primerange(2,n+1)):
   ix=[i for i,S in enumerate(U) if comb(S.bit_count(),d)%p==0]
   if not ix: assert D%p!=0;continue
   Mp=(M[ix,:]%p);keep=np.any(Mp!=0,axis=0);A=Mp[:,keep];expected=len(ix)-(D%p==0)
   # Do not short-circuit at the predicted rank. We check every remaining column.
   assert modrank(A,p,len(ix))==expected,(n,d,p,len(ix))
  # Exact conductor test in the range where the elementary bound predicts all lattice values.
  Q=L//n;coins={L//(s*comb(n,s)) for s in range(d,n+1)};reach={0}
  for j in range(1,3*D+2):
   if any(j-c in reach for c in coins):reach.add(j)
  assert set(range(Q,3*D+2))<=reach
 print("PASS n=",n,"all d; original one-star incidences, every prime; direct SNF through 5, mixed-radix conductor",flush=True)
if __name__=='__main__':
 import sys
 for n in range(1,int(sys.argv[1]) +1 if len(sys.argv)>1 else 9):run(n)
