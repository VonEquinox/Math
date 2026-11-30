"""All linear height sign chambers for m=1, exactly one large transverse class."""
from itertools import combinations
from functools import reduce
from collections import Counter
from pathlib import Path
from math import gcd
import json
P=Path(__file__).resolve().parent
cc=(P/'generic_one_big_dedup.py').read_text().split('\nall0={}',1)[0]
H={'__file__':str(P/'generic_one_big_dedup.py')}
exec(cc,H)
det=H['det'];circ=H['circ'];cr=H['cross'];dot=H['dot']
def prim(A):
 g=gcd(*A)
 if not g:return tuple(A)
 return tuple(t//g for t in A)
def ph(v):return next((a for a in v if a),1)
def root(A):
 B=prim(A)
 return B if ph(B)>0 else tuple(-x for x in B)
def rays(C):
 for G in combinations(C,3):
  V=prim([(-1)**i*det(*(tuple(a[j]for j in range(4)if j!=i)for a in G))for i in range(4)])
  if any(V):
   for t in (1,-1):
    U=tuple(t*x for x in V)
    if U[0]<=0 and U[1]<=0:yield U
def plus(A,B):return tuple(a+b for a,b in zip(A,B))
def rep(C):
 S=[]
 for v in sorted(set(rays(C))):
  p=n=0
  for i,x in enumerate(C):
   d=sum(a*b for a,b in zip(v,x))
   if d>0:p|=1<<i
   if d<0:n|=1<<i
  S.append((v,p,n))
 Q={}
 def dfs(i,v,p,n,d):
  if d and v[0]<0 and v[1]<0 and v[2] and v[3]:Q.setdefault((p,n),v)
  if d==4:return
  for j in range(i,len(S)):
   u,a,b=S[j]
   if p&b or n&a:continue
   dfs(j+1,plus(v,u),p|a,n|b,d+1)
 dfs(0,(0,0,0,0),0,0,0)
 return Q
p0=((0,0),(1,0),(1,0),(-1,0),(0,1),(0,1),(0,-1),(-1,-1))
I=tuple(tuple(int(i==j)for j in range(4))for i in range(4))
m=(0,(2,0,0,1),(2,0,0,1),(4,0,0,0),(2,0,1,0),(2,0,1,0),(8,0,0,0),(8,0,0,1),(0,0,0,0),(0,0,0,0))
M=[0b0111,0b1001,0b1001,0b0001,0b1010,0b1010,0b0010,0b1100,0b0100,0b0100]
S=set();out=[]
for t in (-1,1): # C1 may be same, C2 chosen opposite (else swap).
 XY=(*p0,(-t,-t),(1,1))
 def X(v):
  a,b,c,d=v
  Z=(1,0,0,a,0,0,b,0,c,d)
  return [(*xy,z)for xy,z in zip(XY,Z)]
 X0=X((0,0,0,0));XC=[X(v)for v in I]
 U=set(I)
 for i,j,k in combinations(range(10),3):
  a=det(X0[i],X0[j],X0[k])
  f=tuple(det(x[i],x[j],x[k])-a for x in XC)
  if a:assert not any(f),(i,j,k)
  if any(f):U.add(root(f))
 U=sorted(U)
 RR=rep(U)
 RR1=Counter();N=Counter()
 for v in RR.values():
  L=X(v);ok=True
  for a,b in combinations(L,2):
   g=cr(a,b)
   if not any(g):continue
   O=Counter((x>0)-(x<0)for x in (dot(g,r)for r in L))
   if min(O[1],O[-1])<2 or O[0]>5:ok=False;break
  if not ok:continue
  C=list(circ(L));F=[]
  for c in C:
   l=15
   for j,k in enumerate(M):
    if c>>j&1:l&=k
   F.append(l)
  ct=tuple(sum(bool(j>>i&1)for j in F)for i in range(4))
  if ct!=(2,2,2,4):continue
  N[len(C)]+=1
  if len(C)<19:continue
  k=(tuple(C),tuple(F))
  if k not in S:out.append((len(C),M,C,F,ct));S.add(k)
 print('sign of first nonsaturated C ray',t,'linear forms',len(U),'chambers/walls',len(RR),
       'physical signed totals',dict(sorted(N.items())),flush=True)
print('possible positive-circuit profiles after N≥19',len(out),Counter(q[0]for q in out),flush=True)
(P/'concurrent_m1_transverse_profiles.json').write_text(json.dumps(out)+'\n')
