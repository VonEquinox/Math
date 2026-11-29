"""Direct integer-mod Hasse verification of the multi-hole support theorem.
All rows from original Cartesian points, without CI residues, separators,
or reusing the predicted least degrees for either computed rank."""
import itertools, math, numpy as np
from verify_guardo_first_jumps import rowrank,basis,P
def evalblock(n,d,m,x):
 mons=np.array(basis(n,d));rows=[]
 tables=[np.array([[math.comb(j,s)*pow(v,j-s,P)%P if j>=s else 0 for j in range(d+1)] for s in range(m)],np.int32) for v in x]
 for e in basis(n,m-1):
  r=np.ones(len(mons),np.int32)
  for i in range(n):r=r*tables[i][e[i],mons[:,i]]%P
  rows.append(r)
 return np.asarray(rows)
def dim(axes,T,m,D):
 X=list(itertools.product(*(range(a) for a in axes)));n=len(axes)
 A=[evalblock(n,D,m,x) for x in X];full=rowrank(np.vstack(A));red=rowrank(np.vstack([v for x,v in zip(X,A) if x not in T]))
 return full-red
def HF(T,j):
 return 0 if j<0 else rowrank(np.vstack([evalblock(len(T[0]),j,1,x) for x in T]))
def rho(T):
 for j in range(len(T)):
  if HF(T,j)==len(T):return j
 raise ValueError(T)
if __name__=='__main__':
 ds=[((2,4),[(0,0),(0,1)]),((2,4),[(0,0),(1,1)]),((2,5),[(0,0),(1,1)]),((2,5),[(0,0),(0,1),(1,2)]),((2,5),[(0,0),(0,1),(0,2)]),((2,2,5),[(0,0,0),(1,0,4),(0,1,3)]),((2,2,5),[(0,0,0),(1,0,4)])]
 checks=0
 for A,T in ds:
  gap=max(A)-min(A);s=sum(a-1 for a in A);r=rho(T);c=r+1
  for m in range(1,4):
   d=(m-1)*min(A)+s-r;assert dim(A,T,m,d-1)==0;v=dim(A,T,m,d);assert v>0;checks+=2
   if c<gap:assert v==math.comb(m+A.count(min(A))-2,A.count(min(A))-1)*(len(T)-HF(T,r-1))
   for d0 in range(d,d+gap-c):
    pred=sum(len(T)-HF(T,s-(d0-sum(i*a for i,a in zip(g,A)))-1) for g in basis(len(A),m-1) if sum(g)==m-1)
    assert pred==dim(A,T,m,d0);checks+=1
   print('rectangle',A,'holes',T,'rho',r,'m',m,'first',d,'dimension',v,flush=True)
 for b in (3,4,5):
  A=(2,b);T=[(0,j) for j in range(1,b)]
  for m in [b,b+1,2*b]:
   d=2*m-m//b;assert dim(A,T,m,d-1)==0 and dim(A,T,m,d)>0;checks+=2
   print('sharp failure',A,len(T),'holes',m,'fold true start',d,'versus',2*m,flush=True)
 print('PASS',checks,'raw joint Hasse-rank checks mod',P,flush=True)
