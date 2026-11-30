"""Independent exact generic 4 normals with 9 roots + one single-kernel slot.
Root-only positive circuits are directed cycles. Those using the free slot
are directed trees carrying its 3 native terminals; edge signs are cut sums."""
from itertools import combinations,product,permutations
from functools import lru_cache
from collections import Counter
from math import prod
ED=list(combinations(range(4),2))
ALL=[(i,j)for i in range(4)for j in range(4)if i!=j]
ix={a:i for i,a in enumerate(ALL)}
def axis(e):
 x=[0]*4;x[e[0]]=1;x[e[1]]=-1
 return tuple(x[:3])
R=[axis(e)for e in ALL]
def cross(x,y):return tuple(x[k-2]*y[k-1]-x[k-1]*y[k-2]for k in range(3))
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def h(x):
 return tuple(x)+(-sum(x),)
def cycletab():
 T=[]
 for k in (2,3,4):
  for V in combinations(range(4),k):
   for S in permutations(V[1:]):
    W=(V[0],)+S;E=tuple(ix[a,b]for a,b in zip(W,W[1:]+W[:1]))
    T.append((E,tuple(j for j in range(4)if j not in V)))
 return T
CY=cycletab();assert len(CY)==20
def tree_tab(x):
 V0={i for i,z in enumerate(x)if z};assert len(V0)==3 and sum(x)==0
 T=[]
 for k in (2,3):
  for E in combinations(ED,k):
   D={r for e in E for r in e}
   if not V0<=D or len(D)!=k+1:continue
   def reach(i,e0=None):
    w={i}
    while True:
     w0=set(w)
     for e in E:
      if e!=e0 and w.intersection(e):w.update(e)
     if w==w0:return w
   if reach(*[min(D)])!=D:continue
   dirs=[]
   for a,b in E:
    S=reach(a,(a,b));assert b not in S
    s=-sum(x[j]for j in S)
    if s==0:break
    dirs.append(ix[(a,b)]if s>0 else ix[(b,a)])
   else:T.append((tuple(dirs),tuple(i for i in range(4)if i not in D and not x[i])))
 return T
def support_charts(C):
 for q in product(range(4),repeat=6):
  if sum(q)!=9 or q.count(3)>1:continue
  if [sum(v for j,v in zip(ED,q)if i not in j)for i in range(4)]!=C:continue
  for p in product(*(range(q0+1)for q0 in q)):
   v=[0]*12
   for (a,b),m,n in zip(ED,p,q):v[ix[a,b]]=m;v[ix[b,a]]=n-m
   yield tuple(v)
def side_planes(x):
 D=R+[tuple(x[:3])]
 W=[]
 for i,j in combinations(range(13),2):
  c=cross(D[i],D[j])
  if any(c):W.append((i,j,tuple(dot(t,c)for t in D)))
 return W
count=Counter();D0=Counter();maxN=0
for d in range(4):
 C=[5,5,5,4];C[d]-=1
 profiles=tuple(support_charts(C))
 V=[i for i in range(4)if i!=d]
 for u in V:
  for s in (-1,1):
   x=tuple(0 if i==d else -2*s if i==u else s for i in range(4));S=side_planes(x)
   T0=tree_tab(x)
   for p in profiles:
    a=(*p,1);count['all root sign charts']+=1
    good=True
    for i,j,z in S:
     if not a[i]*a[j]:continue
     b=[sum(m for m,k in zip(a,z)if (k>0)-(k<0)==s)for s in (-1,0,1)]
     if min(b[0],b[2])<2 or b[1]>5:good=False;break
    if not good:continue
    count['side-safe']+=1;height=[0]*4;N=0
    for E,K in CY+T0:
     z=prod(a[i]for i in E);N+=z
     for i in K:height[i]+=z
    if min(height[:3])<3 or height[3]<2:continue
    count['local short']+=1;D0[N]+=1
    maxN=max(maxN,N)
print('root cycles + 3-terminal rooted forests (no determinant census for circuits)',dict(count),dict(sorted(D0.items())),'max',maxN,flush=True)
assert maxN==17
