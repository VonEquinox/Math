"""Generic four planes, two dense, A∩B has no actual raw slot. Retain all
quotient orders/zero pairs and small classes of actual size1+1 or1+2."""
from itertools import combinations,product
from collections import Counter
import json
from pathlib import Path
P=Path(__file__).resolve().parent
def comps(n):
 if n==0:yield ()
 for k in range(1,min(n,3)+1):
  for u in comps(n-k):yield k,*u
def data():
 for m in comps(5):
  if m.count(3)>1:continue
  for p in product(*(range(x+1)for x in m)):
   if sum(p) not in (2,3):continue # A and B have exactly 5 outside slots.
   v=[(x,1 if i<p[x]else -1)for x,n in enumerate(m)for i in range(n)]
   r=[[],[],[]];c0=[]
   for i,j in combinations(range(5),2):
    a,s=v[i];b,t=v[j]
    if s==t:continue
    h=s*(a-b);q=1 if h>0 else 2 if h<0 else 0
    r[q].append((1<<i)|(1<<j));
    if not h:c0.append((1<<i)|(1<<j))
   for i,j,k in combinations(range(5),3):
    a,s=v[i];b,t=v[j];c,u=v[k]
    z=[s*t*(b-a),t*u*(c-b),u*s*(a-c)]
    if all(x>0 for x in z)or all(x<0 for x in z):c0.append((1<<i)|(1<<j)|(1<<k))
   if len(c0)<3:continue
   w=tuple(sum(1<<i for i,(z,s)in enumerate(v)if z==j)for j in range(len(m)))
   c=[sum(1 for b in r[0]if b&x==b)for x in w]
   yield v,m,r,c0,w,c,list(range(-1,len(m)))
D=list(data())
def cross(a,b):
 return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def dot(a,b):return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
def checkplane(v,u):
 U=[(s,0,s*h)for h,s in v]+[(0,s,s*h)for h,s in u]
 for i,j in product(range(5),range(5,10)):
  x=cross(U[i],U[j]);H=[dot(x,y)for y in U]
  p=sum(v>0 for v in H);q=sum(v<0 for v in H)
  if p+q<5 or min(p,q)<2:return False
 return True
def direct(v,u):
 V=[(s,0,s*h)for h,s in v]+[(0,s,s*h)for h,s in u]
 out=[]
 for S in combinations(range(10),2):
  a,b=(V[i]for i in S)
  if not any(cross(a,b))and dot(a,b)<0:out.append(sum(1<<i for i in S))
 for S in combinations(range(10),3):
  a,b,c=(V[i]for i in S)
  X=cross(a,b)
  if dot(X,c) or not any(X):continue
  i=next(k for k,r in enumerate(X)if r)
  W=[X[i],cross(b,c)[i],cross(c,a)[i]]
  if all(x>0 for x in W)or all(x<0 for x in W):out.append(sum(1<<i for i in S))
 for S in combinations(range(10),4):
  a,b,c,d=(V[i]for i in S)
  W=[dot(cross(b,c),d),-dot(cross(a,c),d),dot(cross(a,b),d),-dot(cross(a,b),c)]
  if all(x>0 for x in W)or all(x<0 for x in W):out.append(sum(1<<i for i in S))
 return set(out)
Z=set();M=Counter();C0=Counter();mx=[0,0,0];pre=[0,0,0];checked=0
for v,m,r,a,w,c,da in D:
 for u,n,s,b,z,d,db in D:
  if m.count(3)+n.count(3)>1 or not checkplane(v,u):continue
  k=sum(len(x)*len(y)for x,y in ((r[1],s[2]),(r[2],s[1])))+len(a)+len(b)
  q=direct(v,u)
  assert len(q)==k
  assert q==set(a+[x<<5 for x in b]+[x|(y<<5)for R0,S0 in ((r[1],s[2]),(r[2],s[1]))for x,y in product(R0,S0)])
  checked+=1
  base=[1]*5+[2]*5
  for ca,cb in product(da,db):
   cp=(c[ca]if ca>=0 else 0)+(d[cb]if cb>=0 else 0)
   if not cp:continue
   for ea,eb in product(da,db):
    if ca>=0 and ca==ea or cb>=0 and cb==eb:continue
    ep=(c[ea]if ea>=0 else 0)+(d[eb]if eb>=0 else 0)
    if not ep:continue
    cap=min(5,len(a)+1)+min(5,len(b)+1)
    for nt in (1,2):
     if ep<nt or cap+1+nt<11:continue
     mx[nt]=max(mx[nt],k);pre[nt]+=1
     if k<19:continue
     C0[nt,k]+=1
     occ=base.copy()
     for vv,h in ((ca,4),(ea,8)):
      if vv>=0:
       for i,x in enumerate(v):
        if x[0]==vv:occ[i]|=h
     for vv,h in ((cb,4),(eb,8)):
      if vv>=0:
       for i,x in enumerate(u):
        if x[0]==vv:occ[i+5]|=h
     N=tuple(sorted(a+[x<<5 for x in b]+[x|(y<<5)for R0,S0 in ((r[1],s[2]),(r[2],s[1]))for x,y in product(R0,S0)]))
     assert len(N)==k
     Z.add((nt,k,tuple(occ),N))
print('independent strict 3D cofactor catalogs compared for',checked,'complete chart pairs')
print('sloped dense five-slot types',len(D),'raw viable',pre,'exact max directed circuit N',mx,'viable N>=19 sample visits',dict(sorted(C0.items())))
print('positive physical-role geometry before isomorphisms',len(Z),dict(sorted(Counter((t,n)for t,n,*_ in Z).items())))
(P/'t10_generic_two_dense_zero_intersection_cold_roles.json').write_text(json.dumps(sorted(Z),separators=(',',':'))+'\n')
