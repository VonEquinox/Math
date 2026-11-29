"""Independent F1009 certificate for (a,b,g,u,q)=(5,7,2,2,0), the first
strict intermediate. Seven literal rational lines G, quintic smooth C.
Line seven chosen by the residue equation; verification does NOT use it:
complete original Hasse matrices and a direct lifted degree-12 word."""
import numpy as np,itertools,math,random,sympy as sp
from verify_guardo_first_jumps import P,rowrank,basis
from verify_guardo_multipuncture import evalblock
rng=random.Random(41803);p=P;x,y,t=sp.symbols('x y t');I=list(range(1,6));T=[(u,u*u%p) for u in I];s=sp.Poly(math.prod(t-u for u in I),t,modulus=p);l0=sp.Poly(sum(int(c)*x**(k%2)*y**(k//2) for (k,),c in (s**2).terms()),x,y,modulus=p)
def val(f,X,Y):
 z=0
 for (i,j),c in f.terms():z=(z+int(c)*np.power(X,i,dtype='int64')%p*np.power(Y,j,dtype='int64'))%p
 return z
def cross(a,b):
 v=np.cross(a,b)%p
 if all(v==0):return None
 return v*pow(int(v[np.flatnonzero(v)[0]]),-1,p)%p
for attempt in range(30):
 A=sp.Poly(sum(rng.randrange(p)*x**i*y**j for i,j in basis(2,3)),x,y,modulus=p);C=l0+sp.Poly(y-x*x,x,y,modulus=p)*A;c=C.as_expr();f=sp.groebner([c,sp.diff(c,x),sp.diff(c,y)],x,y,modulus=p,order='grevlex')
 top=sp.Poly(sum(int(z)*x**i for (i,j),z in C.terms() if i+j==5),x,modulus=p)
 if list(f)==[1] and top.degree()==5 and sp.gcd(top,top.diff()).degree()==0:break
else:raise RuntimeError('no smooth curve')
print('smooth quintic C0+(y-x^2)*A, integer coefficients A=',A.terms(),flush=True)
E=[]
for X in range(p):
 Z=val(C,X,np.arange(p,dtype='int64')); E += [(X,int(j)) for j in np.flatnonzero(Z==0)]
Q=np.c_[np.array(E),np.ones(len(E),dtype='int64')];pt=[E.index(v) for v in T];qT=Q[pt];Tset=set(pt)
cy=[int(val(C.diff(y),z,z*z)) for z in I];sp1=[int(s.diff().eval(z))%p for z in I];assert min(cy)>0
for outer in range(100):
 lines=[];seen=set()
 for j in range(6):
  for it in range(10000):
   if j<5:v=cross(Q[pt[j]],Q[rng.randrange(len(E))])
   else:v=cross(*[Q[i] for i in rng.sample(range(len(E)),2)])
   if v is None:continue
   pts=set(np.flatnonzero(Q@v%p==0))
   if len(pts)!=5 or (pts&seen) or (pts&Tset)!=(set([pt[j]]) if j<5 else set()):continue
   seen|=pts;lines.append(v);break
  else:raise RuntimeError('not enough split lines')
 w=[]
 for i,z in enumerate(I):
  r=(lines[i][0]+2*z*lines[i][1])%p
  for j,v in enumerate(lines):
   if i!=j:r=r*int(qT[i]@v%p)%p
  w.append(int(r)*pow(cy[i]*sp1[i]**2%p,-1,p)%p)
 Z=np.array(w)@qT%p
 if not np.any(Z):raise RuntimeError('exception, random line all profiles')
 for j in rng.sample(range(len(E)),len(E)):
  v=cross(Z,Q[j])
  if v is None:continue
  cs=set(np.flatnonzero(Q@v%p==0))
  if len(cs)==5 and not cs&seen:lines.append(v);seen|=cs;break
 if len(lines)==7:break
else:raise RuntimeError('no matched split pencil')
print('7 actual affine rational factors G', [v.tolist() for v in lines], 'smooth points in chart',len(E),'selected pencil vertex',Z.tolist(),flush=True)
red=[E[i] for i in sorted(seen-Tset)];X=red+T;assert len(red)==30 and len(X)==35
print('red',red,'white',T,flush=True)
print('jacobian reciprocal equation',int(qT@lines[-1]@np.array(w))%p,flush=True)
for m,d in [(1,8),(2,12),(3,17),(4,22)]:
 for D in [d-1,d]:
  ev=[evalblock(2,D,m,v) for v in X];h0=rowrank(np.concatenate(ev))-rowrank(np.concatenate(ev[:len(red)]));assert (h0>0)==(D==d),(m,D,h0)
  print('m,D,raw shortening=',m,D,h0,flush=True)
# A direct raw coefficient solution with f(P)=1 at each individual white tested separately.
m=2;D=12;Ered=np.concatenate([evalblock(2,D,m,v) for v in red]);r=rowrank(Ered)
for v in T:assert rowrank(np.vstack([Ered,evalblock(2,D,1,v)]))==r+1
print('PASS, including nonzero value possible on each white, 5 tests')
