from pathlib import Path
P=Path(__file__).resolve().parent
G=(P/'verify_t10_s3_four_9root_forest.py').read_text()
exec(G[:G.index('count=Counter();')])
from fractions import Fraction as F
p0=(P/'t10_s3_four_singleton_8root_external.py').read_text()
x0={'__file__':__file__};exec(p0[p0.index('from itertools'):p0.index('E={}\nfor k')],x0)
N0=x0['Q0'];V0={}
for y in x0['cells'](x0['zz'](0,F(1,2))).values():
 f=tuple((a>0)-(a<0)for a in [dot(y,q)for q in N0])
 V0.setdefault(f,h(y))
assert len(V0)==62
def alltree(x):
 T=[]
 for k in (2,3):
  for E in combinations(ED,k):
   def reach(a,omit):
    y={a}
    while True:
     v=set(y)
     for e in E:
      if e!=omit and v.intersection(e):y.update(e)
     if y==v:return y
   if any(sum(x[v]for v in reach(i,None))for i in range(4)):continue
   R=[]
   for a,b in E:
    h=reach(a,(a,b));z=-sum(x[i]for i in h)
    if b in h or not z:break
    R.append(ix[(a,b)]if z>0 else ix[(b,a)])
   else:T.append((tuple(R),tuple(i for i in range(4)if not x[i]and all(i not in s for s in E))))
 return T
def chart(x,C):
 Q=tuple(support_charts(C));A=tuple(CY+alltree(x));S=side_planes(x)
 H=Counter();ct=0
 for p in Q:
  a=(*p,1);flag=True
  for i,j,z in S:
   if not (a[i] and a[j]):continue
   b=[sum(m for m,k in zip(a,z)if (k>0)-(k<0)==w)for w in (-1,0,1)]
   if min(b[0],b[2])<2 or b[1]>5:flag=False;break
  if not flag:continue
  ct+=1;K=[0]*4;N=0
  for R,J in A:
   z=prod(p[i]for i in R);N+=z
   for j in J:K[j]+=z
  if min(K[:3])>=3 and K[3]>=1:H[N]+=1
 return ct,H
T=Counter();C0=0
for x in V0.values():
 c,r=chart(x,[5,5,5,3]);T.update(r);C0+=c
print('9 roots + any exterior directed forest',C0,dict(sorted(T.items())),'maximum',max(T),flush=True)
assert max(T)==17 and sum(T.values())==1024
T=Counter();C0=0
for d in range(4):
 v=[i for i in range(4)if i!=d];b=[5,5,5,4];b[d]-=1
 for j in v:
  for s in (-1,1):
   x=tuple(0 if i==d else -2*s if i==j else s for i in range(4))
   c,r=chart(x,b);T.update(r);C0+=c
print('9 roots + any single-kernel directed forest',C0,dict(sorted(T.items())),'maximum',max(T),flush=True)
assert max(T)==19 and T[19]==24 and C0==3894
