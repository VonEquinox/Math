"""Complete over-approximation of degree-four doubled A in the full ten-direction/eight-triple stratum. Keep every signed rank-three bracket completion consistent with the actual abscissa/ordinate orders and all necessary Grassmann-Pluecker signs. Even a nonrealizable admitted completion is retained. Exhaustive down to actual 11-slot native rank table, with exact native target assignment gates in a separate program."""
from ten_eight_ordered_pencils import *
from itertools import product
from functools import reduce
from collections import Counter
import gzip
F=h=Path(__file__).resolve().parent;C3=list(combinations(range(10),3));ind={v:i for i,v in enumerate(C3)}
def idx(p):
 v=ind[tuple(sorted(p))];sg=(-1)**sum(bool(p[i]>p[j])for i in range(3)for j in range(i+1,3));return v,sg
GP=[]
for p in range(10):
 for a,b,c,d in combinations((v for v in range(10)if v!=p),4):
  GP.append([(idx((p,a,b)),idx((p,c,d)),+1),(idx((p,a,c)),idx((p,b,d)),-1),(idx((p,a,d)),idx((p,b,c)),+1)])
def patterns():
 for nh in (2,3):
  for H in combinations(combinations(range(4),2),nh):
   if len({i for i,j in H})<nh or len({j for i,j in H})<nh:continue
   pr=list(range(8))
   def un(i):
    while i!=pr[i]:i=pr[i]
    return i
   for i,j in H:pr[un(2*i)]=un(2*j+1)
   cls=sorted({un(i)for i in range(8)});orders=[]
   for v in permutations(cls):
    Y=tuple(v.index(un(i))for i in range(8))
    if all(Y[2*i]<Y[2*i+1]for i in range(4)):orders.append(Y)
   par=[tuple(2*v+(s^(j%2))for j,v in enumerate(t))for t in combinations(range(4),3)for s in range(2)]
   for T in combinations(par,4-nh):
    if len({tuple(x//2 for x in t)for t in T})!=len(T)or any(len(set(p)&set(q))>1 for p,q in combinations(T,2))or any(len(set(p)&{2*i,2*j+1})>1 for p in T for i,j in H):continue
    for Y in orders:
     if all(Y[i]<Y[j]<Y[k]or Y[i]>Y[j]>Y[k]for i,j,k in T):yield H,T,Y
def fixed(H,T,Y):
 z={(0,2+2*i,3+2*i)for i in range(4)}|{(1,2+2*i,3+2*j)for i,j in H}|{tuple(2+j for j in p)for p in T};assert len(z)==8
 coords=[(0,1,0),(1,0,0)]+[(i//2,Y[i],1)for i in range(8)]
 W=[]
 for p in C3:
  a,b,c=p;q=d3(*(coords[i]for i in p))
  if p in z:W.append(0);continue
  v=[i-2 for i in p]
  if a>=2 and len({i//2 for i in v})==3 and len({Y[i]for i in v})==3 and (Y[v[0]]<Y[v[1]]<Y[v[2]]or Y[v[0]]>Y[v[1]]>Y[v[2]]):W.append(9);continue
  assert q;W.append((q>0)-(q<0))
 return W
def complete(W):
 u={i:j for j,i in enumerate(v for v,x in enumerate(W)if x==9)};n=len(u);bad=set();full=(1<<n)-1
 for G in GP:
  v=[];xs=set()
  for(a,s),(b,t),r in G:
   if W[a]==0 or W[b]==0:continue
   c=r*s*t;z=[]
   for i in (a,b):
    if W[i]==9:z.append(u[i]);xs.add(u[i])
    else:c*=W[i]
   v.append((z,c))
  if not v:continue
  x=tuple(sorted(xs));mask=sum(1<<j for j in x)
  for a in range(1<<len(x)):
   m=sum(1<<x[j]for j in range(len(x))if a>>j&1)
   q=[s*(-1)**sum(1 for j in g if not m>>j&1)for g,s in v]
   if min(q)==max(q):bad.add((mask,m))
 if (0,0)in bad:return
 order=sorted(bad,key=lambda z:z[0].bit_count());freq=Counter(j for m,w in bad for j in range(n)if m>>j&1)
 def go(A,V):
  while True:
   flag=False
   for m,w in order:
    if (V^w)&m&A:continue
    l=m&~A
    if not l:return
    if not l&(l-1):flag=True;A|=l;V|=(~w)&l
   if not flag:break
  if A==full:
   yield tuple((1 if V>>u[i]&1 else -1)if w==9 else w for i,w in enumerate(W));return
  g=max((j for j in range(n)if not A>>j&1),key=lambda j:freq[j]);p=1<<g;yield from go(A|p,V);yield from go(A|p,V|p)
 yield from go(0,0)
def native(w,nid):
 V=[0,0,1]+list(range(2,10));sg=[1,1,1,1,-1,1,-1,1,-1,1,-1] # finite y-low plus, y-up minus
 def br(a,b,c):
  m,t=idx((a,b,c));return w[m]*t
 def dt(i,j,k):
  a,b,c=V[i],V[j],V[k]
  return br(a,b,c)*sg[i]*sg[j]*sg[k]if len({a,b,c})==3 else 0
 S=[]
 for a,b,c in combinations(range(11),3):
  if dt(a,b,c)or len({V[a],V[b],V[c]})<3:continue
  p=next(i for i in range(11)if dt(i,a,b));qs=[dt(p,b,c),-dt(p,a,c),dt(p,a,b)]
  if min(qs)>0 or max(qs)<0:S.append((a,b,c))
 for a,b,c,d in combinations(range(11),4):
  qs=[dt(b,c,d),-dt(a,c,d),dt(a,b,d),-dt(a,b,c)]
  if min(qs)>0 or max(qs)<0:S.append((a,b,c,d))
 C=sorted([sum(1<<j for j in u)for u in S],key=lambda v:(v.bit_count(),-v));sh=sum(v.bit_count()==3 for v in C);assert sh==12;N=len(C);assert N<64
 ztri={sum(1<<i for i in p)for p,x in zip(C3,w)if not x};assert len(ztri)==8 and all(not(all((m^(1<<i))in ztri for i in range(10)if m>>i&1))for m in range(1024)if m.bit_count()==4);rank=[(min(m.bit_count(),2)if m in ztri else min(m.bit_count(),3))for m in range(1024)]
 sides=[]
 for s in C:
  if s.bit_count()!=3:sides.append(0);continue
  a,b,*_=[i for i in range(11)if s>>i&1];sgn=[dt(a,b,i)for i in range(11)];ax=(sum(1<<i for i,v in enumerate(sgn)if v>0),sum(1<<i for i,v in enumerate(sgn)if v<0))
  if not min(ax):return N,[]
  sides.append(ax[0])
 A=[j for j,c in enumerate(C)if c.bit_count()==3 and c&1];B=[j for j,c in enumerate(C)if c.bit_count()==3 and c&2];O=[j for j,c in enumerate(C)if c.bit_count()==3 and not(c&3)];assert len(A)==len(B)==len(O)==4
 flip=[C.index(c^3 if ((c&1)>0)!=((c&2)>0)else c)for c in C];rankline=' '.join(map(str,V+rank));P=[]
 for m in B: # at most one nongenuine, and not among four genuine off-a; name its double B by actual source relabelling
  mask=(1<<12)-1^(1<<m);t=[f'tens{nid}_{nid}_{mask} {N} '+' '.join(map(str,C))+' 1',' '.join(map(str,flip)),'1 0 1',rankline,' '.join(map(str,sides))];P.append([mask,*t])
 return N,P
def run():
 W={};cf=Counter();gp=0;pat=set()
 for H,T,Y in patterns():
  raw=fixed(H,T,Y);cf['templates']+=1;cf['unknown-max']=max(cf['unknown-max'],raw.count(9));w0=list(complete(raw));cf['GP-nonempty']+=bool(w0);cf['W-total']+=len(w0)
  for w in w0:W.setdefault(w,(H,T,Y));pat.add((H,T))
 print('PASS exact all source signs by elementary monotonicity + finite Grassmann-Pluecker necessary truth table',dict(cf),'deduplicated',len(W),'geometric incidence H/T',len(pat),flush=True);allrows={};info={};hist=Counter()
 for i,(w,scope)in enumerate(sorted(W.items())):
  n,b=native(w,i);info[i]=(scope,w,n);hist[n]+=1
  if b and n>=30:allrows[i]=b
 with gzip.open(P/'degree4_full_native.gz','wt')as f:json.dump(allrows,f,separators=(',',':'))
 with gzip.open(P/'degree4_full_charts.gz','wt')as f:json.dump(info,f,separators=(',',':'))
 print('PASS signed 10-axis 11-slot maps with 12 positive shorts and >=11 protected genuine subset, all underlying sign atlases',dict(sorted(hist.items())),'eligible native',len(allrows),'branches',sum(map(len,allrows.values())),flush=True)
if __name__=='__main__':run()
