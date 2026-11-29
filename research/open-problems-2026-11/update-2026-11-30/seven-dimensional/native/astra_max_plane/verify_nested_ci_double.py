"""Plane nested CI. Compare the binary (and nonbinary) coefficient-ideal formula
to original Hasse ranks independently at every D. Both original families are
products of real affine lines over F1009; excluded 4 or 6 points need not be collinear.
"""
import numpy as np,math,itertools,random
from verify_guardo_first_jumps import P as p,basis,rowrank
from verify_guardo_multipuncture import evalblock
from verify_white_jet_dual import inv
rng=random.Random(420921)
def run(a,b,u,v):
 T=[(i,j) for i in range(u) for j in range(v)];t=len(T);assert min(a,b)>=t
 def lc(P):
  vals=np.array([1,rng.randrange(1,p)],dtype='int64');return np.r_[vals,-vals@P%p]
 def gen(n):return [lc(P0) for P0 in T]+[np.array([1,rng.randrange(1,p),rng.randrange(p)],dtype='int64') for _ in range(n-t)]
 for rep in range(100):
  F,G=gen(a),gen(b);X=[]
  for l,j in itertools.product(F,G):
   W=np.cross(l,j)%p
   if not W[2]:break
   X.append(tuple(int(z) for z in W[:2]*pow(int(W[2]),-1,p)%p))
  if len(set(X))==a*b:break
 else:raise RuntimeError('split transversality')
 assert set(T)<=set(X)
 R=[P for P in X if P not in T];J=[]
 for i,P in enumerate(T):
  Q=np.array(P+(1,)); l=math.prod((P[0]-s) for s in range(u) if s!=P[0])%p;j=math.prod((P[1]-s) for s in range(v) if s!=P[1])%p
  z=[]
  for K in (F,G):
   t0=math.prod(int(L@Q%p) for k,L in enumerate(K) if k!=i)%p
   z.extend([K[i][0]*t0*pow(l,-1,p)%p,K[i][1]*t0*pow(j,-1,p)%p])
  J.append(z)
 J=np.array(J,dtype='int64')
 d=[a,b,a+b-u-v];s=[a+b-v,a+b-u];kappa=sum(s)-3;deg=[a-u,a-v,b-u,b-v]
 def h(n):return (n+1)*(n+2)//2 if n>=0 else 0
 def E(t):return np.vstack([evalblock(2,t,1,P) for P in T]) if t>=0 else np.zeros((len(T),0),dtype='int64')
 for D in range(0,kappa+3):
  N=sum(h(D-d[i]-d[j]) for i in range(3) for j in range(i,3))-sum(h(D-z-y) for z in d for y in s)+h(D-sum(s))
  N0=h(D-2*a)+h(D-a-b)+h(D-2*b)-h(D-2*a-b)-h(D-a-2*b)
  t=kappa-D;C=np.hstack([J[:,i,None]*E(t-w)%p for i,w in enumerate(deg)]);pred=N-N0+rowrank(E(t))-rowrank(C)
  RR=np.vstack([evalblock(2,D,2,P) for P in R]);XX=np.vstack([RR]+[evalblock(2,D,2,P) for P in T]);got=rowrank(XX)-rowrank(RR)
  assert got==pred,(a,b,u,v,D,got,pred)
 print('outer',(a,b),'inner',(u,v),'white',len(T),'red',len(R),'native checks',kappa+3,flush=True)
 return kappa+3
if __name__=='__main__':
 print('PASS',sum(run(*arg) for arg in [(4,5,1,2),(4,5,2,2),(5,6,2,2),(6,7,2,3)]),'nested inner CI full-degree comparisons')
