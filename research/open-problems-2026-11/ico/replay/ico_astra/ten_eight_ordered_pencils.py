"""Two-centre coordinates for actual ten-direction, degree-four doubled pencil. A and E are the two signed axes at infinity (vertical and horizontal). Lower end L_i positive, upper U_i negative on each of four signed native columns. Positivity of horizontal E-triples requires L_i=U_j with i<j. A nonhorizontal positive triple must choose endpoint signs +,-,+ or -,+,- in increasing x order. Strict necessary y ordering and exact rational projective witnesses. Status OPEN for any not certified either way."""
from itertools import combinations,permutations
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict,Counter
import math,json,random,sys
P=Path(__file__).resolve().parent/'ten_eight';P.mkdir(exist_ok=True)
def d2(a,b):return a[0]*b[1]-a[1]*b[0]
def d3(a,b,c):return a[0]*d2(b[1:],c[1:])-a[1]*d2((b[0],b[2]),(c[0],c[2]))+a[2]*d2(b[:2],c[:2])
def ispos(gs):
 a,b,c=gs
 for i,j in ((0,1),(0,2),(1,2)):
  s=[v[i]*w[j]-v[j]*w[i]for v,w in ((b,c),(c,a),(a,b))]
  if any(s):return min(s)>0 or max(s)<0
 raise AssertionError
def make_geom(x,y,H,T):
 G=[(0,1,0),(1,0,0)]
 for i in range(4):G.extend([(x[i],y[2*i],1),(-x[i],-y[2*i+1],-1)])
 Z={v for v in combinations(range(10),3)if not d3(*(G[i]for i in v))};want={(0,2+2*i,3+2*i)for i in range(4)}|{(1,2+2*i,3+2*j)for i,j in H}|{tuple(2+j for j in p)for p in T}
 if Z!=want:return None
 assert len(Z)==8 and all(ispos([G[i]for i in p])for p in Z)
 # Literal supports for the 11 signed sources: duplicated A at slots 0,1, E at 2, then 8 proper ground points.
 V=[G[0]]+G;C=[]
 for w in combinations(range(11),3):
  if not d3(*(V[i]for i in w)) and len({i if i>=2 else 0 for i in w})==3 and ispos([V[i]for i in w]):C.append(w)
 for w in combinations(range(11),4):
  a,b,c,d=[V[i]for i in w];q=[d3(b,c,d),-d3(a,c,d),d3(a,b,d),-d3(a,b,c)]
  if min(q)>0 or max(q)<0:C.append(w)
 return dict(x=[str(t)for t in x],y=y,N=len(C),short=sum(len(c)==3 for c in C))
def system(y,T,seed=7):
 X=[]
 for p in T:
  row=[0]*4;i,j,k=p;row[i//2]=y[j]-y[k];row[j//2]=y[k]-y[i];row[k//2]=y[i]-y[j];X.append((row[1],row[2],-row[3]))
 if len(X)==2:
  a,b,c=X[0];d,e,f=X[1];g=a*e-b*d
  if not g:return []
  return [[F(0),F(c*e-b*f,g),F(a*f-c*d,g),F(1)]]
 a,b,c=X[0];xx=[]
 for v in [F(1,3),F(2,3),F(1,2),F(7,19),F(13,23),F(1,5),F(4,5),F(1,11),F(10,11)]:
  xx.append([F(0),v,F(c-a*v,b),F(1)]if b else[F(0),F(c,a),v,F(1)])
 return xx
def enum(trials=35):
 e0=list(combinations(range(4),2));T0=[tuple(2*v+(s^(i%2))for i,v in enumerate(t))for t in combinations(range(4),3)for s in range(2)];o={};stats=Counter();seed=random.Random(573820);checks=Counter();pos={}
 for nh in(2,3):
  for H in combinations(e0,nh):
   if len({i for i,j in H})<nh or len({j for i,j in H})<nh:continue
   pr=list(range(8))
   def un(i):
    while i!=pr[i]:i=pr[i]
    return i
   for i,j in H:pr[un(2*i)]=un(2*j+1)
   cls=sorted({un(i)for i in range(8)});order=[]
   for t in permutations(cls):
    y=[t.index(un(i))for i in range(8)]
    if all(y[2*i]<y[2*i+1]for i in range(4)):order.append(y)
   assert len(order)<=20;hedges=[{2*i,2*j+1}for i,j in H]
   for T in combinations(T0,4-nh):
    if len({tuple(x//2 for x in t)for t in T})!=len(T):continue
    if any(len(set(p)&set(q))>1 for p,q in combinations(T,2)) or any(len(set(p)&e)>1 for p in T for e in hedges):continue
    ky=str((H,T));orders=[y for y in order if all(y[i]<y[j]<y[k]or y[i]>y[j]>y[k]for i,j,k in T)];stats[nh,'linear']=stats[nh,'linear']+1
    if not orders:stats[nh,'monotonicity']+=1;continue
    found=None
    for os in orders:
     if found:break
     for tr in range(trials):
      ns=len(cls);a=[0]
      for k in range(ns-1):a.append(a[-1]+(1 if tr==0 else seed.randrange(1,37)))
      y=[a[s]for s in os]
      for x in system(y,T):
       if all(x[j]<x[j+1]for j in range(3)):
        z=make_geom(x,y,H,T)
        if z:found=z;break
      if found:break
    if found:pos[ky]=found;stats[nh,'achieved']+=1
    else:o[ky]=orders;stats[nh,'open']+=1
 print('SOURCE literal increasing-x necessary types and actual geometric signed realization witnesses',dict(stats),'not classified',len(o),flush=True)
 (P/'direct_pos.json').write_text(json.dumps(pos,separators=(',',':'))+'\n');(P/'direct_open.json').write_text(json.dumps(o,separators=(',',':'))+'\n')
if __name__=='__main__':enum()
