from itertools import combinations,product
from collections import Counter
import random
from functools import lru_cache
def co(n,k):
 if k==1:yield(n,);return
 for j in range(n+1):
  for z in co(n-j,k-1):yield(j,*z)
def unit(n):return [tuple(1-i for i in vs)for vs in co(n-2,n)]
def trace(c,v):return sum(w for i,w in enumerate(c)if v>>i&1)==1
def put(d,n=5):return tuple(d.get(i,0)for i in range(n))
def cut(i,j):return put({i:1,j:1})
def Y(l,i):return put({k:(-1 if k==i else 1)for k in(0,1,2,l)})
def expected(s):return trace(Y(3,3),s)+2*trace(Y(4,0),s)+sum(trace(cut(i,3),s)for i in(0,1,2))+trace(cut(0,4),s)-trace(cut(1,2),s)
U=unit(5);S={}
for c in U:
 H=[s for s in range(32)if trace(c,s)]
 W=[sum(1-2*((s&q).bit_count()%2)for s in H)for q in range(32)if q.bit_count()==4]
 key=tuple(sorted((1-i for i in c if i!=1),reverse=True));v=Counter(W);assert S.setdefault(key,v)==v
assert len(U)==35 and S=={(3,):Counter({-4:4,-8:1}),(2,1):Counter({0:4,-12:1}),(1,1,1):Counter({0:5})}
print('PASS all35 genuine four-dimensional unit frequencies',S,flush=True)
for m in (1,2,3,4,5,7):
 DK=[]
 if m==1:
  DK=[(Y(3,3),1),(Y(4,0),1),(Y(4,0),1),(cut(0,3),1),(cut(0,4),1),(put({1:1,2:1,3:2}),2),(put({1:1,2:1,3:2}),2)]
 else:
  za,zb=((m-2,1,1),(2,m-1,m-1))if m%2 else((m,0,0),(0,m,m))
  for i in range(3):
   DK += [(Y(3,i),1)]*za[i]+[(Y(4,i),1)]*zb[i]+[(cut(i,3),1)]*((za[i]+m)//2)+[(cut(i,4),1)]*(zb[i]//2)
 assert len(DK)==6*m+(m==1)
 for v in range(32):assert m*expected(v)==sum(sum(w for i,w in enumerate(c)if v>>i&1)==dd for c,dd in DK)
 print('PASS actual deck scale',m,'planes',len(DK),'all32 labels',flush=True)
print('native15 target count',dict(sorted(Counter(expected(v)for v in range(1,16)).items())),flush=True)
E=((0,1),(0,2),(1,2));others=[2,1,0]
@lru_cache(None)
def choices(y,d):
 return [(*rs[:3],rs[3])for rs in co(y,4)if all(rs[i]+rs[3]>=d[i]and(rs[i]+rs[3]-d[i])%2==0 for i in range(3))]
def amin(y,d):
 if (sum(d)-y)%2:return None
 vv=[]
 for p in (0,1):
  h=tuple((a-p)%2 for a in d)
  if any(d[i]+sum(h)-h[i]>y for i in range(3)):continue
  A=max(0,(sum(d)-y)//2,*(d[i]+d[j]+h[3-i-j]-y for i,j in E))
  A+=(p-A)%2
  if A<=y-sum(h):vv.append(A)
 if not vv:return None
 a=min(vv);return a,tuple(max(k-a,(k-a)%2)for k in d)
case=0
for y in range(7):
 for d in product(range(-2,y+2),repeat=3):
  r=amin(y,d);opts=choices(y,d);assert (r is None)==(not opts)
  if opts:assert r[0]==min(z[-1]for z in opts)
  case+=1
print('PASS closed-form minimum leaf vs ALL genuine local distributions',case,flush=True)
def formula(Y,ds,D):
 loc=[amin(y,d)for y,d in zip(Y,ds)]
 if None in loc:return False
 s=sum(y-r[0]for y,r in zip(Y,loc));L=tuple(sum(r[1][i]for r in loc)for i in range(3))
 return all((D[e]-sum(d[i]+d[j]for d in ds))%2==0 and D[e]<=s-L[3-i-j]for e,(i,j)in enumerate(E))and sum(D)<=2*s
rng=random.Random(636509);ct=Counter()
for rep in range(14000):
 T=rng.choice((1,2,3,4));Y=[rng.randrange(1,6)for _ in range(T)]
 if rep%2==0:
  ds=[]
  for y in Y:
   z=rng.choice(list(co(y,4)));ds.append(tuple(z[i]+z[3]-2*rng.randrange(4)for i in range(3)))
 else:ds=[tuple(rng.randrange(-1,y+2)for _ in range(3))for y in Y]
 if rep%4==0:D=tuple(2*rng.randrange(-1,1+sum(Y)//2)+(sum(d[i]+d[j]for d in ds)%2)for i,j in E)
 else:D=tuple(rng.randrange(-1,2+sum(Y))for _ in range(3))
 opts=[choices(y,d)for y,d in zip(Y,ds)];actual=False
 for z in product(*opts):
  x=[sum(v[i]for v in z)for i in range(3)]
  if all(x[i]+x[j]>=D[e]and(x[i]+x[j]-D[e])%2==0 for e,(i,j)in enumerate(E)):
   actual=True;break
 assert actual==formula(Y,ds,D),(Y,ds,D);ct[actual]+=1
print('PASS integer triangular interface vs independently enumerated per-petal orientations',dict(ct),flush=True)
def acc(r):
 vals=[i for i,v in enumerate(r)if v]
 return len(vals)==2 and all(r[i]==1 for i in vals)or len(vals)==4 and set(range(3))<=set(vals) and sorted(r[i]for i in vals)==[-1,1,1,1]
base={c for c in U if acc(c)};assert len(base)==18
for t in (2,3,4,5):
 N=3+t;rows=unit(N);n0=len(rows)
 for j in range(t):
  ix=(0,1,2,*[3+(i!=j)for i in range(t)])
  def fold(c):
   z=[0]*5
   for i,x in zip(ix,c):z[i]+=x
   return tuple(z)
  rows=[c for c in rows if fold(c)in base]
 assert all(acc(c)for c in rows)and len(rows)==(18 if t==2 else 3+7*t)
 print('PASS native triangular exposure',t,'complete unit candidates',n0,'retained',len(rows),flush=True)
