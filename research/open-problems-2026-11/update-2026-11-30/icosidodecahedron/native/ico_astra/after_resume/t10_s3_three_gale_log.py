"""Exact rank-three residual chirotopes for three true kernel coordinate
planes, with no slot outside them. Three-plane determinants reduce to
linear comparisons in logarithms; zero boundary chambers are retained."""
from real_rays import H,P
from native_graph_k5_planar_truecircuits import rec
from itertools import combinations,product
from functools import lru_cache
from collections import Counter
from math import gcd
import json,sys
R=json.loads((P/'t10_s3_three_direction_refined.json').read_text())
keep=sorted({int(l.split()[0])for l in (P/'t10_s3_three_native_match_candidates.dat').open()})
AX=((1,2),(0,2),(0,1))
f=[0,1,2,3,5,5]
@lru_cache(None)
def ORDS(n):
 L=[]
 for n0 in range(n+1):
  U=[q for k in range(n0+1)for q in rec(k,n0)]
  V=[q for k in range(n-n0+1)for q in rec(k,n-n0)]
  for a,b in product(U,V):
   r=tuple((-1,p,q)for p,q in a)+tuple((1,p,q)for p,q in b)
   if all(p+q<=4 for s,p,q in r):L.append(r)
 return tuple(L)
def sgn(x):return (x>0)-(x<0)
def det(a,b,c):return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def plan(a,i,ex):
 j,k=AX[i];D=[]
 for z,m in enumerate(a[j]):
  D.extend((0,(-1)**z)for _ in range(m))
 for z,m in enumerate(a[k]):
  D.extend((1,(-1)**z)for _ in range(m))
 for r,(s,n,m) in enumerate(ex):
  D.extend((2+r,(1,s*(2**r)))for _ in range(n))
  D.extend((2+r,(-1,-s*(2**r)))for _ in range(m))
 def p(o):
  if o[0]>1:return o[1]
  return (o[1],0) if o[0]==0 else (0,o[1])
 def d(y,z):
  a,b=p(y);c,d=p(z);return sgn(a*d-b*c)
 count=sum(x[0]==y[0] and p(x)!=p(y)for x,y in combinations(D,2))
 for x,y,z in combinations(D,3):
  r,g,h=d(x,y),d(y,z),d(z,x)
  count+=bool(r and r==g==h)
 return count
def all_nom(a,E,c):
 X=[];P0=[];O0=[]
 for i,aa in enumerate(a): 
  for q,m in enumerate(aa):
   for _ in range(m): 
    v=[0]*3;v[i]=(-1)**q
    X.append((tuple(v),i,None,0,(-1)**q))
 z=3;V=0
 for i,r in enumerate(E):
  j,k=AX[i];P1=[];b=None
  for j0,(s,p,q) in enumerate(r):
   P1.append((V,s))
   if b is not None and b[1]==s:O0.append((b[0],V))
   b=(V,s)
   for sig,m in ((1,p),(-1,q)):
    for _ in range(m):
     a=[0]*3;a[j]=sig;a[k]=sig*s*2**j0
     X.append((tuple(a),z,i,V,sig))
   V+=1;z+=1
  P0.append(P1)
 # Outside slot, if present, is left for a rigorous overcover bound,
 # never given an arbitrary concrete geometric sign by this exact code.
 assert len(X)==10-c
 return X,P0,O0,V
def fme(n,C):
 C=list(set(C))
 for z in range(n):
  D={}
  for c,b in C:
   if not any(c):
    if b>0:return False
    continue
   D[c]=max(D.get(c,-10**20),b)
  C=list(D.items())
  if not C:return True
  m=min(range(len(C[0][0])),key=lambda j:sum(c[j]>0 for c,b in C)*sum(c[j]<0 for c,b in C))
  P=[(c,b)for c,b in C if c[m]>0];Q=[(c,b)for c,b in C if c[m]<0]
  C=[(c[:m]+c[m+1:],b)for c,b in C if c[m]==0]
  for p,s in P:
   for q,t in Q:
    x,y=-q[m],p[m];h=tuple(x*u+y*v for j,(u,v)in enumerate(zip(p,q))if j!=m);b=x*s+y*t
    if not any(h):
     if b>0:return False
     continue
    d=gcd(*h,b)
    C.append((tuple(v//d for v in h),b//d))
 return all(b<=0 for c,b in C)
def phases(P0,O0,n):
 P={};V=[];C0=[]
 for a,b in O0:
  h=[0]*n;h[a]=-1;h[b]=1;C0.append((tuple(h),1))
 for x,y,z in product(*P0):
  a,s=x;b,t=y;c,u=z
  if s*u==t:continue
  h=[0]*n;h[a]=h[c]=1;h[b]=-1
  P[a,b,c]=len(V);V.append(tuple(h))
 def go(z,C,b):
  if z==len(V):
   yield P,b;return
  h=V[z];g=tuple(-v for v in h)
  for u,l in ((-1,[(g,1)]),(1,[(h,1)]),(0,[(h,0),(g,0)])):
   if fme(n,C+l):
    yield from go(z+1,C+l,(*b,u))
 yield from go(0,C0,())
triples={n:tuple(combinations(range(n),3))for n in (9,10)}
def signs(X,P0,order,n,Ps):
 L=[];U=[]
 for i,j,k in triples[len(X)]:
  v=[X[z]for z in (i,j,k)]
  if any(t[2] is None for t in v)or len({t[2]for t in v})!=3:
   L.append(sgn(det(*(t[0]for t in v))));U.append(None);continue
  p=[t[2]for t in v];z=sorted(v,key=lambda t:t[2]);W=tuple(t[3]for t in z)
  if W not in Ps:
   L.append(sgn(det(*(t[0]for t in v))));U.append(None);continue
  d=(-1)**sum(p[i]>p[j]for i,j in ((0,1),(0,2),(1,2)))
  d*=z[0][4]*z[1][4]*z[2][4]
  ss=sgn(z[0][0][2])*z[0][4]*sgn(z[2][0][1])*z[2][4]
  ts=sgn(z[1][0][2])*z[1][4]
  assert ss==-ts
  U.append((Ps[W],d*ss,d*ts));L.append(0)
 return L,U
def evals(L,U,p):
 return [v if u is None else (u[1]if p[u[0]]>0 else u[2]if p[u[0]]<0 else 0)for v,u in zip(L,U)]
if __name__=='__main__':
 st=[];D=Counter();path=P/'t10_s3_three_gale_detwork.dat'
 sel={int(x)for x in sys.argv[1:]}if len(sys.argv)>1 else set(keep)
 for id in sorted(sel):
  a,b,T,W=R[id];c=10-sum(map(sum,a))-sum(b)
  E=[[s for s in ORDS(b[i])if plan(a,i,s)>=2]for i in range(3)]
  D[id,'local']+=0
  for F in product(*E):
   W=[plan(a,i,s)for i,s in enumerate(F)]
   if min(W)<2 or sum(f[x]for x in W)<11:continue
   D[id,'local']+=1
   X,M,J,n=all_nom(a,F,c)
   Y=None
   for p,b0 in phases(M,J,n):
    if Y is None:Y=signs(X,M,J,n,p)
    L,U=Y;A=evals(L,U,b0)
    st.append((id,c,tuple(W),tuple((r,s)for v,r,g,x,s in X),A))
    D[id,'chamber closures']+=1
  print('true log-sign coordinate residual chart',id,'outside slots',c,'local',D[id,'local'],'joint exact sign vectors',D[id,'chamber closures'],flush=True)
 print('all local-plus-global exact log sign states',len(st),flush=True)
 with path.open('w')as f1:
  print(len(st),file=f1)
  for id,c,W,x,A in st:print(id,c,*W,*(v for t in x for v in t),*A,file=f1)
