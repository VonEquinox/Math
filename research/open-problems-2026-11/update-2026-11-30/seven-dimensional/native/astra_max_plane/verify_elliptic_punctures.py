"""Raw Hasse evaluations on explicit finite-field smooth cubic CI(3,b)'s,
with selected nine-point divisor torsion, and independent elliptic group arithmetic.
Writes only stdout. Prime p matches the raw Hasse implementation, no CAS."""
import random,numpy as np,itertools,math,functools
from verify_guardo_multipuncture import evalblock
from verify_guardo_first_jumps import rowrank,P
rng=random.Random(191677)
p=P;O=None
def ecadd(x,y,A):
 if x is None:return y
 if y is None:return x
 X,Y=x;U,V=y
 if X==U and (Y+V)%p==0:return None
 z=((3*X*X+A)*pow(2*Y,-1,p) if x==y else (V-Y)*pow((U-X)%p,-1,p))%p
 w=(z*z-X-U)%p;return (w,(z*(X-w)-Y)%p)
def ecmul(x,n,A):
 y=None
 while n:
  if n&1:y=ecadd(y,x,A)
  x=ecadd(x,x,A);n//=2
 return y
def neg(x):return None if x is None else (x[0],(-x[1])%p)
sq={}
for j in range(p):sq.setdefault(j*j%p,[]).append(j)
def setup(t):
 for A,B in itertools.product(range(1,9),range(1,24)):
  if (4*A**3+27*B**2)%p==0:continue
  pts=[(x,y) for x in range(p) for y in sq.get((x**3+A*x+B)%p,())];n=len(pts)+1
  if n%t:continue
  for u in rng.sample(pts,min(len(pts),24)):
   z=ecmul(u,n//t,A)
   if ecmul(z,t,A) is None and all(ecmul(z,i,A) is not None for i in range(1,t)):
    return A,B,n,pts,z
 raise RuntimeError(t)
def finish(pts,k,z,A,avoid):
 for _ in range(1000):
  ls=rng.sample([v for v in pts if v not in avoid],k-1);w=z
  for u in ls:w=ecadd(w,neg(u),A)
  if w is not None and w not in avoid and w not in ls:return ls+[w]
 raise RuntimeError('no sample')
def ih(c,sm,m,d,A):
 k=d-3*m;out=math.comb(k+2,2) if k>=0 else 0
 for e in range(1,m+1):
  l=3*k+(9-c)*e
  if l>0:out+=l
  if l==0 and ecmul(sm,e,A) is None:out+=1
 return out
cnt=0
for t,b in [(1,4),(2,5),(3,4),(4,5),(5,4),(7,5),(12,4)]:
 A,B,n,pts,z=setup(t);red=finish(pts,9,z,A,set());white=finish(pts,3*b-9,neg(z),A,set(red));X=red+white
 base=rowrank(np.concatenate([evalblock(2,b,1,v) for v in X]))
 assert math.comb(b+2,2)-base==math.comb(b-1,2)+1
 vtot=functools.reduce(lambda u,v:ecadd(u,v,A),X,None);assert vtot is None
 print('tau',t,'b',b,'E coefficients',A,B,'E group size',n,'sum red',z,'red',red,'white',white,flush=True)
 for m in sorted(set([1,2,3,min(7,t),min(7,max(1,t-1)),min(8,t+1),min(8,2*t)])):
  for d in [3*m-1,3*m,3*m+1]:
   E=[evalblock(2,d,m,x) for x in X];full=rowrank(np.concatenate(E));r=rowrank(np.concatenate(E[:9]));w=full-r
   assert math.comb(d+2,2)-r==ih(9,z,m,d,A),(t,m,d,r)
   assert math.comb(d+2,2)-full==ih(len(X),None,m,d,A)
   if d==3*m:assert w==m//t,(t,m,d,w)
   if d<3*m:assert w==0
   if d>3*m:assert w>0
   # Also validate arbitrary c>=10 including the only possible degree-zero correction layer.
   nn=min(len(X),10+(m+d)%3);sm=functools.reduce(lambda u,v:ecadd(u,v,A),X[:nn],None)
   rr=rowrank(np.concatenate(E[:nn]));assert math.comb(d+2,2)-rr==ih(nn,sm,m,d,A),(nn,sm,m,d)
   cnt+=3
 print('raw tests cumulative',cnt,flush=True)
print('PASS',cnt,'original Hasse ranks, including first delayed failures and full raw Hilbert laws')
