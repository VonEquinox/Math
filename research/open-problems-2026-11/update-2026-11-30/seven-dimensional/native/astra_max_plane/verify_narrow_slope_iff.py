"""Generate real split quartic/quintic incidence over GF(1009), from scratch, 
with two collinear admitted white points. Fix tangent quartic, change fifth
real line to achieve or destroy the matched derivative ratios. Also test a
nontangent quartic. Direct original red/white Hasse ranks, never use HB shifts.
"""
import numpy as np,random,math,sympy as sp
from verify_guardo_first_jumps import P,rowrank,basis
from verify_guardo_multipuncture import evalblock
rng=random.Random(2938704);x,y=sp.symbols('x y');T=[(1,0),(2,0)];p=P
def val(f,X,Y):
 z=0
 for (i,j),c in f.terms(): z=(z+int(c)*np.power(X,i,dtype='int64')%p*np.power(Y,j,dtype='int64'))%p
 return z
def cross(a,b):
 v=np.cross(a,b)%p
 if all(v==0):return None
 return v*pow(int(v[np.flatnonzero(v)[0]]),-1,p)%p
def poly(deg):return sp.Poly(sum(rng.randrange(p)*x**i*y**j for i,j in basis(2,deg)),x,y,modulus=p)
def run(tangent):
 H=sp.Poly((x-1)*(x-2),x,y,modulus=p)
 while True:
  U=H if tangent else poly(2);A=poly(3);C=H*U+sp.Poly(y,x,y,modulus=p)*A;c=C.as_expr()
  if any(int(val(A,*z))==0 for z in T) or (not tangent and any(int(val(U,*z))==0 for z in T)):continue
  f=sp.groebner([c,sp.diff(c,x),sp.diff(c,y)],x,y,modulus=p,order='grevlex');top=sp.Poly(sum(int(z)*x**i for (i,j),z in C.terms() if i+j==4),x,modulus=p)
  if list(f)==[1] and top.degree()==4 and sp.gcd(top,top.diff()).degree()==0:break
 E=[]
 for X in range(p):
  Z=val(C,X,np.arange(p,dtype='int64'));E += [(X,int(j)) for j in np.flatnonzero(Z==0)]
 Q=np.c_[np.array(E),np.ones(len(E),dtype='int64')];Tids=set(E.index(z) for z in T)
 assert len(Tids)==2
 for attempt in range(100):
  seen=set();ls=[]
  for i in range(4):
   for it in range(10000):
    fr=E.index(T[i]) if i<2 else rng.randrange(len(E))
    v=cross(Q[fr],Q[rng.randrange(len(E))]); 
    if v is None:continue
    S=set(np.flatnonzero(Q@v%p==0))
    if len(S)!=4 or S&seen or S&Tids!=(set([fr]) if i<2 else set()):continue
    seen|=S;ls.append(v);break
   else:raise RuntimeError('split generator')
  # (G4/H)(i)/A(i): exact derivative of the restricted product at two simple roots.
  z=[]
  for i in range(len(T)):
   P0=Q[E.index(T[i])];v=int(ls[i][0]);
   for j,l in enumerate(ls):
    if j!=i:v=v*int(P0@l%p)%p
   z.append(v*pow(int(val(A,*T[i]))*(2*T[i][0]-3)%p,-1,p)%p)
  pt=(z[0]*Q[E.index(T[0])]-z[1]*Q[E.index(T[1])])%p
  latest={}
  for m in ([False,True] if tangent else [False]):
   for i in range(15000 if not m else len(E)):
    v=cross(pt,Q[i]) if m else cross(Q[rng.randrange(len(E))],Q[rng.randrange(len(E))])
    if v is None or (int(pt@v)%p==0)!=m:continue
    S=set(np.flatnonzero(Q@v%p==0));
    if len(S)!=4 or S&seen:continue
    latest[m]=(v,S);break
  if len(latest)==(2 if tangent else 1):break
 else:raise RuntimeError('no matched line')
 print('smooth affine verified, tangent',tangent,'U',U.terms(),'A',A.terms(),flush=True)
 for match,(v,S) in latest.items():
  X=[E[i] for i in sorted((seen|S)-Tids)]+T;assert len(X)==20
  ratios=[z[i]*int(v@Q[E.index(t)]%p)%p for i,t in enumerate(T)]
  print('line factors',[l.tolist() for l in ls+[v]],'V/A ratios',ratios,'red18',X[:-2],flush=True)
  for m in [1,2,3,4]:
   d=4*m+2-(m>=2 and match);spc=[]
   for D in range(d-1,d+1):
    es=[evalblock(2,D,m,z) for z in X];spc.append(rowrank(np.vstack(es))-rowrank(np.vstack(es[:-2])))
   print('matched',match,'m',m,'d',d,'V at d-1,d',spc,flush=True)
   assert spc[0]==0 and spc[1]>=1
   if match and m>=2:assert spc[1]==1
run(True);run(False);print('PASS 24 original Hasse ranks + 2 complete affine smooth/transverse curves',flush=True)
