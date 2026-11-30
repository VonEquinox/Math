"""Exact/overcover rank3 circuit charts, transverse unique big, common axis m=2.

Same-oriented axis slots: every off-axis height is nonpositive and circuit
masks are exact from 2D projected orientation signs, without side filtering.
Opposite axis slots: only (3,3,2) off counts remain, no exotic axes.
All determinants homogeneous linear in 3 real free heights (or constant).
"""
from collections import Counter
from itertools import combinations,combinations_with_replacement,product
from functools import lru_cache
from pathlib import Path
from math import gcd
from fractions import Fraction as F
import json

P=Path(__file__).resolve().parent
ns={'__file__':str(P/'generic_one_big_dedup.py')}
exec((P/'generic_one_big_dedup.py').read_text().split('\nall0={}',1)[0],ns)
circ=ns['circ'];dot=ns['dot'];cross=ns['cross'];det=ns['det'];same=ns['same'];mk=ns['mask']
cs0={'__file__':str(P/'generic_one_big_sweep.py')}
exec((P/'generic_one_big_sweep.py').read_text().split('\ndef functions(',1)[0],cs0)
cap=cs0['C']
def cr2(a,b):return a[0]*b[1]-a[1]*b[0]
def scal(s,v):return tuple(s*z for z in v)
def opp(a,b):return not cr2(a,b) and dot(a,b)<0
def shore(V):
 for a,b in combinations(V,2):
  g=cross(a,b)
  if not any(g):continue
  S=Counter((z>0)-(z<0)for z in (dot(g,v)for v in V))
  if min(S[1],S[-1])<2 or S[0]>5:return False
 return True
def c2(V):
 for i,j in combinations(range(len(V)),2):
  if opp(V[i],V[j]):yield i,j
 for i,j,k in combinations(range(len(V)),3):
  a,b,c=V[i],V[j],V[k]
  if same((cr2(b,c),-cr2(a,c),cr2(a,b))):yield i,j,k
def lab(a,b):return (1<<a)|(8 if b else 0)
def hallmark(X,M,C,case):
 assert len(X)==len(M)==10
 C=tuple(sorted(set(C)))
 F=[]
 for q in C:
  d=15
  for j,k in enumerate(M):
   if q>>j&1:d&=k
  F.append(d)
 S=tuple(sum(bool(q>>j&1)for q in F)for j in range(4))
 N=len(C)
 if min(S[:3])<2 or S[3]<4:return
 stats[(case,0,N)]+=1
 for i,j in combinations(range(3),2):
  if sum(bool(q&((1<<i)|(1<<j)))for q in F)<=3:return
 if N<19:return
 stats[(case,1,N)]+=1
 for i in range(1,16):
  m=1+sum(bool(q&i)for q in F);k=2*i.bit_count()+3*bool(i&8)
  if cap[min(N+1,31)][min(m,31)]<k:return
 stats[(case,2,N)]+=1
 R[(M,C,tuple(F),case)]=(N,M,C,F,S,case)

# Same-oriented common pair: no physical side filter on chosen height gauge,
# because those necessary conditions might vary while the circuit sets cannot.
A,B,C=(1,0),(0,1),(-1,-1)
stats=Counter(); R={}
def same_lift(og,case):
 V=tuple(x for x,k,bel in og); z=tuple(k for x,k,bel in og)
 M=(7,7,*(bel for x,k,bel in og))
 L=[]
 for Q in c2(V):
  m=mk(i+2 for i in Q)
  if any(z[i]for i in Q):L.extend((m|1,m|2))
  else:L.append(m)
 hallmark((None,)*10,M,L,case)
T=[F(-2),F(-1),F(1,3),F(2,3),F(2),F(3)]
for signs in product((-1,1),repeat=5):
 for t,u in combinations_with_replacement(T,2):
  og=[]
  for g,(s,v) in enumerate(zip(signs,(A,B,C))):
   og.extend(((scal(s,v),0,lab(g,True)),(scal(-s,v),1,lab(g,False))))
  og.extend(((scal(signs[3],(1,t)),0,8),(scal(signs[4],(1,u)),0,8)))
  same_lift(og,'same-222')
for signs in product((-1,1),repeat=6):
 a,b,f,g,h,x=signs
 if a==b==f:continue
 for t in (-1,F(1,2),2):
  og=[(scal(a,A),0,9),(scal(b,A),0,9),(scal(f,A),1,1),
      (scal(g,B),0,10),(scal(-g,B),1,2),(scal(h,C),0,12),(scal(-h,C),1,4),
      (scal(x,(1,t)),0,8)]
  same_lift(og,'same-322')

I=((1,0,0),(0,1,0),(0,0,1))
def primitive(p):
 g=gcd(*p)
 return p if g==0 else tuple(x//g for x in p)
def canonical(p):
 p=primitive(p)
 a=next(x for x in p if x)
 return p if a>0 else tuple(-x for x in p)
@lru_cache(None)
def heights(P):
 V=set()
 for x,y in combinations(P,2):
  z=primitive(cross(x,y))
  if any(z):V.add(z);V.add(tuple(-k for k in z))
 S=[]
 for v in sorted(V):
  a=b=0
  for i,z in enumerate(P):
   q=dot(z,v)
   if q>0:a|=1<<i
   if q<0:b|=1<<i
  S.append((v,a,b))
 Y={}
 def rec(v,a,b,k,n):
  if n and all(v):Y.setdefault((a,b),v)
  if n==3:return
  for j in range(k,len(S)):
   u,p,q=S[j]
   if a&q or b&p:continue
   rec(tuple(x+y for x,y in zip(u,v)),a|p,b|q,j+1,n+1)
 rec((0,0,0),0,0,0,0)
 return tuple(Y.values())
tot=Counter()
for u,v,w in product(range(4),range(4),range(3)):
 if u+v+w!=5:continue
 zero=(tuple(j for j in range(u))+tuple(3+j for j in range(v))+tuple(6+j for j in range(w)))
 if u==v==3:continue
 M=(7,7,*(lab(g,i in zero)for i,g in enumerate((0,0,0,1,1,1,2,2))))
 G=[i for i in range(8)if i not in zero];assert len(G)==3
 for s in product((-1,1),repeat=8):
  if len(set(s[:3]))!=2 or len(set(s[3:6]))!=2 or s[6]==s[7]:continue
  W=tuple(scal(j,g)for j,g in zip(s,(A,A,A,B,B,B,C,C)))
  if sum(1 for _ in c2([W[i]for i in zero]))<4:continue
  if sum(u==z for u in W for z in (A,B,C))==0:pass
  def vx(h):
   Q=dict(zip(G,h))
   return [(0,0,1),(0,0,-1),*[(x,y,Q.get(i,0))for i,(x,y)in enumerate(W)]]
  base=vx((0,0,0));xp=[vx(i)for i in I]
  form=set(I)
  for i,j,k in combinations(range(10),3):
   a=det(base[i],base[j],base[k])
   f=tuple(det(z[i],z[j],z[k])-a for z in xp)
   if a:assert not any(f)
   if any(f):form.add(canonical(f))
  dict0=heights(tuple(sorted(form)));tot['oriented occupancy']+=1;tot['sign panels']+=len(dict0)
  for f in dict0:
   X=vx(f)
   if not shore(X):continue
   tot['side passes']+=1
   hallmark(X,M,list(circ(X)),'mixed-332')
print('m2 mixed exact sign upper cover',dict(tot),flush=True)
for name in ('same-222','same-322','mixed-332'):
 print(name,[(j,{n:v for (g,k,n),v in sorted(stats.items())if g==name and k==j})for j in range(3)],flush=True)
print('profile counts',dict(sorted(Counter((q[-1],q[0])for q in R.values()).items())),flush=True)
(P/'concurrent_m2_transverse_profiles.json').write_text(json.dumps(sorted(R.values()),separators=(',',':'))+'\n')
