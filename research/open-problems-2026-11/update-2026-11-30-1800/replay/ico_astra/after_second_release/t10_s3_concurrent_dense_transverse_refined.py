"""Exact low-dimensional heights for 3 concurrent dense kernels (common 3 slots)
and one true transverse pure pair. First keep only mathematically proved
necessary local/scalar conditions; no physical factor constraints assumed."""
from itertools import combinations,product
from fractions import Fraction as F
from collections import Counter,defaultdict
from functools import lru_cache
from math import gcd,lcm
import json
def det2(a,b):return a[0]*b[1]-a[1]*b[0]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2]for i in range(3))
def evalf(a,t):return sum(v*t**i for i,v in enumerate(a))
def mult(a,b):
 z=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):z[i+j]+=x*y
 return z
def add(a,b,k=1):return [x+k*y for x,y in zip(a,b)]
def dp(R,d):
 if d==2:
  (a,b),(c,e)=R;return add(mult(a,e),mult(c,b),-1)
 (a,b,c),(d,e,f),(g,h,i)=R
 return add(add(mult(a,add(mult(e,i),mult(f,h),-1)),mult(b,add(mult(f,g),mult(d,i),-1))),mult(c,add(mult(d,h),mult(e,g),-1)))
def factor(a):
 while a and not a[-1]:a=a[:-1]
 if not a:return []
 while a and not a[0]:a=a[1:]
 while len(a)>1 and sum(a)==0:
  b=[];v=0
  for x in a[:-1]:
   v-=x;b.append(v)
  assert v==a[-1];a=b
 return a
def rays(A,d):
 S=set()
 for R in combinations(A,d-1):
  if d==2:x=(R[0][1],-R[0][0])
  else:x=cross(*R)
  if not any(x):continue
  for s in (-1,1):
   u=v=0
   for i,a in enumerate(A):
    w=s*dot(a,x)
    if w>0:u|=1<<i
    if w<0:v|=1<<i
   S.add((u,v))
 return tuple(S)
def signs(A,d):
 R=rays(A,d);T=set(R)
 for n in range(1,d):
  U=set()
  for a,b in T:
   for c,e in R:
    if not(a&e or b&c):U.add((a|c,b|e))
  T|=U
 return T
def proj(t,s):
 V=[(u*a,u*b)for a,b in ((1,0),(1,1),(0,1))for u in (1,-1)]
 return V+[(s,s*t)]
def corr(t,s):
 P=proj(t,s);L=[]
 for a,b in ((0,1),(2,3),(4,5)):
  c=[0]*7;c[a]=c[b]=1;L.append(c)
 for i,j,k in combinations(range(7),3):
  z=det2(P[j],P[k]),-det2(P[i],P[k]),det2(P[i],P[j])
  if all(u<0 for u in z)or all(u>0 for u in z):
   L.append((i,j,k))
 assert len(L)==8;return L
N=Counter();T=Counter();out=[];FF=Counter();other=set()
for a,s in product((F(-2),F(-1),F(-1,2),F(1,4),F(1,2),F(3,4),F(3,2),F(2),F(3)),(-1,1)):
 L=corr(a,s);SS=[3,12,48]+[sum(1<<i for i in x)for x in L[3:]]
 full4=[]
 for I in combinations(range(7),4):
  h=sum(1<<i for i in I);f=[j for j,v in enumerate(SS)if v&h==v]
  if len(f)==2 and (SS[f[0]]|SS[f[1]])==h:full4.append(f)
 def mat(t):
  P=proj(t,s);U=list(L[:3]);P0=proj(a,s)
  for i,j,k in L[3:]:
   z=det2(P[j],P[k]),-det2(P[i],P[k]),det2(P[i],P[j])
   u=det2(P0[j],P0[k]);v=[0]*7
   for i0,b in zip((i,j,k),z):v[i0]=b*(1 if u>0 else -1)
   U.append(v)
  return U
 C0,C1=mat(0),mat(1)
 for d in (2,3):
  for x in combinations(range(7),d):
   U=127^sum(1<<i for i in x)
   if sum(h&U==h for h in SS)<2:continue
   W=[tuple((q[i],r[i]-q[i])for i in x)for q,r in zip(C0,C1)]+[tuple((int(i==j),0)for j in range(d))for i in range(d)]
   I0=list(combinations(range(7),3))
   def mat3(t):
    Q=proj(t,s);R=[]
    for i,j,k in I0:
     u=[0]*7;u[i],u[j],u[k]=det2(Q[j],Q[k]),-det2(Q[i],Q[k]),det2(Q[i],Q[j])
     R.append(u)
    return R
   W0,W1=mat3(0),mat3(1)
   W += [tuple((q[i],r[i]-q[i])for i in x)for q,r in zip(W0,W1)]
   for sub in combinations(W,d):
    u=tuple(factor(dp(sub,d)))
    if len(u)>1:other.add(u)
   L0=[tuple(evalf(v,a)for v in u)for u in W]
   for pos,neg in signs(L0,d):
    CM=(1<<d)-1
    if (((pos|neg)>>8)&CM)!=CM:continue
    H=[1 if pos>>i&1 else -1 if neg>>i&1 else 0 for i in range(8)]
    zp=pc=0 # local count uses number of signs among original outside heights
    npos=((pos>>8)&CM).bit_count();nneg=((neg>>8)&CM).bit_count()
    Q=proj(a,s)
    si={w:1 if pos>>(8+d+j)&1 else -1 if neg>>(8+d+j)&1 else 0 for j,w in enumerate(I0)}
    both=[]
    for i,j in combinations(range(7),2):
     t=det2(Q[i],Q[j]);t=(t>0)-(t<0)
     P0=[si.get(tuple(sorted((i,j,k))),0)*(1 if k<i or k>j else -1)for k in range(7)if k not in (i,j)]
     if t or any(P0):both.append((t,P0.count(1),P0.count(-1)))
    for p in (1,3):
     n=3-p
     if p+npos<2 or n+nneg<2:continue
     ext=[(a+(p if t==1 else n if t==-1 else 0),b+(n if t==1 else p if t==-1 else 0))for t,a,b in both]
     if any(min(a,b)<2 or a+b<5 for a,b in ext):continue
     sh=[p*n+(1 if h==0 else p if h<0 else n)for h in H[:3]]
     if min(sh)<3:continue
     cnt=p*n+sum(1 if h==0 else p if h<0 else n for h in H)+sum(H[u]*H[w]==-1 for u,w in full4)
     N[p,d]=max(N[p,d],cnt)
     if cnt>=19:
      out.append((str(a),s,x,H,p,cnt,sh));T[p,d,cnt]+=1
print('remaining determinant factors after t and t-1',sorted(other),flush=True)
assert all(len(p)==2 and F(-p[0],p[1]) in (-1,F(1,2),2) for p in other)
print('exact height signs and true transverse pair: max N',dict(N),'≥19 cases',dict(T),'total',len(out),flush=True)
open('t10_s3_concurrent_dense_transverse_refined_charts.json','w').write(json.dumps(out,separators=(',',':'))+'\n')
