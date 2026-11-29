'''Local-jet finite checks on Conjecture 2.5(2), the DISTINCT generic-square-curve question. A successful full determinant is generic evidence with a rigorous specialization implication; a deficient determinant alone proves nothing. No all-a assertion.''' 
import numpy as np,sys,random,math,time
from scipy.signal import fftconvolve
from five_centered_low_peak import low_peak_full
a,m,p,seed=map(int,sys.argv[1:]);rng=random.Random(seed);Z=np.zeros((m,m),dtype=np.int64);one=Z.copy();one[0,0]=1;s=np.roll(one,1,axis=0);t=np.roll(one,1,axis=1);mask=np.add.outer(np.arange(m),np.arange(m))<m
terms={(u,v):(rng.randrange(p),rng.randrange(p)) for n in range(2,a+1) for u in range(n+1) for v in [n-u]};terms.update({(1,0):(1,0),(0,1):(0,1)})
def mul(x,y):return (np.rint(fftconvolve(x,y,mode='full')[:m,:m]).astype(np.int64)%p)*mask
def inv(x):
 assert x[0,0]==1;g=one;d=1
 while d<m:g=mul(g,(2*one-mul(g,x))%p);d*=2
 return g
def powers(X,Y):
 A=[one];B=[one]
 for i in range(a):A.append(mul(A[-1],X));B.append(mul(B[-1],Y))
 return {(i,j):mul(A[i],B[j]) for i in range(a+1) for j in range(a+1-i)}
def evaluate(X,Y):
 xp=powers(X,Y);F=Z.copy();G=Z.copy();A=Z.copy();B=Z.copy();C=Z.copy();D=Z.copy()
 for (u,v),(f,g) in terms.items():
  F+=f*xp[u,v];G+=g*xp[u,v];
  if u:A+=u*f*xp[u-1,v];C+=u*g*xp[u-1,v]
  if v:B+=v*f*xp[u,v-1];D+=v*g*xp[u,v-1]
 return F%p,G%p,A%p,B%p,C%p,D%p
X=s.copy();Y=t.copy();d=1
while d<m:
 F,G,A,B,C,D=evaluate(X,Y);F=(F-s)%p;G=(G-t)%p;dJ=inv((mul(A,D)-mul(B,C))%p);X=(X-mul(dJ,(mul(D,F)-mul(B,G))%p))%p;Y=(Y-mul(dJ,(mul(A,G)-mul(C,F))%p))%p;d*=2
F,G,*_=evaluate(X,Y);assert np.array_equal(F,s) and np.array_equal(G,t);pw=powers(X,Y);h=m-1;idx,jdx=np.array([(i,w-i) for w in range(h) for i in range(w+1)]).T;M=[]
for u in range(a-1):
 for v in range(a-1-u):
  if not(u+v):continue
  for i in range(m):
   I=i-idx;J=h-i-jdx;ids=(I>=0)&(J>=0);z=np.zeros(len(idx),np.uint8);z[ids]=pw[u,v][I[ids],J[ids]];M.append(z)
M=np.array(M);print('a,m,p,seed,full-curve residue shape=',a,m,p,seed,M.shape,flush=True);print('full square minor',low_peak_full(M,p),flush=True)
