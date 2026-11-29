"""Explicit arrow symmetric matrices, integer equations C and B encoded by
linear forms; certify good reductions, reconstruct every rational point used,
then test ordinary and fat rank at the sharp threshold. No theta data are fed
into Hasse matrices. Base prime p=1009, zero-dimensional test is exact Groebner.
"""
import itertools,math,random,sys
import numpy as np,sympy as sp
from verify_guardo_first_jumps import rowrank,P
from verify_guardo_multipuncture import evalblock
p=P;x,y=sp.symbols('x y');inv=[0]+[pow(i,-1,p) for i in range(1,p)]
def nullrow(A,n):
 a=np.array(A,dtype='int64').reshape(-1,n)%p;k=0;pc=[]
 for j in range(n):
  ls=np.flatnonzero(a[k:,j])
  if not len(ls):continue
  t=k+int(ls[0]);a[[k,t]]=a[[t,k]];a[k]=a[k]*inv[a[k,j]]%p
  for i in range(len(a)):
   if i!=k:a[i]=(a[i]-a[i,j]*a[k])%p
  pc.append(j);k+=1
  if k==len(a):break
 if len(pc)!=n-1:return None
 f=next(i for i in range(n) if i not in pc);u=np.zeros(n,dtype='int64');u[f]=1
 for j,i in enumerate(pc):u[i]=-a[j,f]%p
 return u
def inter(u,v):
 q=np.cross(u,v)%p
 if not q[2]:return None
 return tuple(map(int,q[:2]*inv[q[2]]%p))
def norm(z):return z*inv[next(int(c) for c in z if c)]%p
def lin(A):return sp.Poly(int(A[0])*x+int(A[1])*y+int(A[2]),x,y,modulus=p)
def run(a):
 rng=random.Random(8317+17*a);L=[[rng.randrange(1,50) for _ in range(3)] for i in range(a)];V=[[rng.randrange(1,50) for _ in range(3)] for i in range(a-1)];L=np.array(L);V=np.array(V)
 R0=[inter(L[i],L[j]) for i,j in itertools.combinations(range(1,a),2)]+[inter(L[i],V[i-1]) for i in range(1,a)]
 assert None not in R0 and len(set(R0))==math.comb(a,2)
 ll=[lin(u) for u in L];vv=[lin(u) for u in V];C=math.prod(ll)
 for i in range(1,a):C-=vv[i-1]**2*math.prod(ll[j] for j in range(1,a) if i!=j)
 c=C.as_expr();g=sp.groebner([c,sp.diff(c,x),sp.diff(c,y)],x,y,modulus=p,order='grevlex');assert list(g)==[1],g
 un=sp.Poly(sum(int(z)*x**i for (i,j),z in C.terms() if i+j==a),x,modulus=p);assert un.degree()==a and sp.gcd(un,un.diff()).degree()==0
 print('smooth a=',a,'F1009 unit affine Groebner, simple infinity divisor; L=',L.tolist(),'spokes=',V.tolist(),flush=True)
 E=[];U=[]
 leaves=L[1:]
 for X in range(p):
  W=np.vstack((np.full(p,X),np.arange(p),np.ones(p,dtype='int64')))
  l=L@W%p;v=V@W%p;z=l[0].copy()
  for w in l[1:]:z=z*w%p
  for h in range(a-1):
   w=v[h]**2%p
   for j in range(a-1):
    if j!=h:w=w*l[j+1]%p
   z=(z-w)%p
  for Y in np.flatnonzero(z==0):
   S=np.diag(l[:,Y]);S[0,1:]=S[1:,0]=v[:,Y];u=nullrow(S,a);assert u is not None;E.append((X,int(Y)));U.append(u)
 U=np.vstack(U);Q=np.c_[np.array(E),np.ones(len(E),dtype='int64')];I0={i for i,u in enumerate(U) if u[0]==0};assert set(E[i] for i in I0)==set(R0)
 IR=set(I0);J=[]
 for it in range(100000):
  i,j=rng.sample(list(range(len(E))),2);z=norm(np.cross(Q[i],Q[j])%p);h=set(np.flatnonzero(Q@z%p==0))
  if len(h)==a and not (IR&h):
   IR|=h;J.append(z.tolist())
   if len(J)==a-1:break
 assert len(J)==a-1
 t=math.comb(a,2)
 for it in range(150000):
  inds=rng.sample([i for i in range(len(E)) if i not in IR],a-1);w=nullrow(U[inds],a)
  if w is None:continue
  IW=set(np.flatnonzero(U@w%p==0))
  if len(IW)==t and not (IR&IW):break
 else:raise RuntimeError('not split, increase attempts')
 red=[E[i] for i in sorted(IR)];T=[E[i] for i in sorted(IW)];X=red+T;b=2*a-2;h=math.comb(a-1,2);assert len(red)==a*a+h-1 and len(X)==a*b
 print('degree b=',b,'minors box: red e0, white vector',w.tolist(),'extrared lines',J,'#curvePts',len(E),'reduced',len(red),len(T),'tries',it,flush=True)
 print('red=',red,flush=True);print('white=',T,flush=True)
 E1=np.array([evalblock(2,b,1,z)[0] for z in X]);assert math.comb(b+2,2)-rowrank(E1)==math.comb(b-a+2,2)+1
 cases=[(m,(2*a-2 if m==1 else m*a+a-3)) for m in [1,2,3,4]]
 for m,tD in cases:
  for D in (tD-1,tD):
   ev=[evalblock(2,D,m,z) for z in X];v0=rowrank(np.concatenate(ev))-rowrank(np.concatenate(ev[:len(red)]))
   assert (v0>0)==(D==tD),(a,m,D,v0)
   print('sharp witness a,b,m,D,difference',a,b,m,D,v0,flush=True)
  # one less puncture, still keeping at least a^2+h red points; compare to measured ordinary support threshold.
  if m in (2,3):
   nn=len(red)+1
   def dd(D,j):
    ev=[evalblock(2,D,j,z) for z in X];return rowrank(np.concatenate(ev))-rowrank(np.concatenate(ev[:nn]))
   d1=next(i for i in range(3*a+1) if dd(i,1)>0);D=(m-1)*a+d1
   assert dd(D-1,m)==0 and dd(D,m)>0
   print('one-point transition',a,b,m,'actual d1',d1,'exact shifted',D,flush=True)
 print('PASS good reduction and all original-coordinate ranks a=',a,flush=True)
for a in list(map(int,sys.argv[1:])) or [4,5]:run(a)
