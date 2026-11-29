"""Independent real-coordinate and exact capacity replay of the entire 4+3+3 original branch; no LP, no general hash-based chart catalogue, no physical-pole file used. Directly intersect all 435 native chords with all 15 antipodal lines over Q(phi)."""
import sys,os
from pathlib import Path
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')]
from itertools import combinations,product
from fractions import Fraction
from math import prod,lcm
from collections import Counter,defaultdict
from functools import lru_cache
from gamma_dd_census import catalog,E,SS
from construct_ico import build,U,neg,add,dot
from refined_cnf import O,sign,sub,mul
from residual_screen import div
from nine_four_split_stress import group,Krows
import json
Odir=h/'nine_intersect';G=group()
def placements():
 S=range(9);big=set(range(4));Z=Counter()
 for x,y in combinations(map(set,combinations(S,3)),2):
  if len(x&y)>1 or len(x&big)>1 or len(y&big)>1 or x&y&big:continue
  for a,b in combinations(S,2):
   mult=[1+int(i in(a,b)) for i in S]
   if max(sum(mult[i]for i in u)for u in(big,x,y))>6:continue
   C=[set(t)for t in combinations(big,3)]
   # A plane with four simple distinct axes has at most two positive triples: new point inside cone of two consecutive rays; or equivalently, the positive dependencies form a <=2 dimensional pointed cone and every minimal support is an extreme ray.
   for m in range(3):
    for cq in combinations(C,m):
     A=sum(prod(mult[i]for i in t)for t in cq)
     for B,T in product([0,prod(mult[i]for i in x)],[0,prod(mult[i]for i in y)]):
      if A+B+T<11:continue
      assert a in set.intersection(*cq)and b in set.intersection(*cq)and len(cq)==2 and len(set.union(*cq))==4;Z[A,*sorted((B,T))]+=1
      if B==T==2:assert len((x&{a,b})|(y&{a,b}))==2
 assert Z=={(8,1,2):3000,(8,2,2):540}
 return Z
def legal_poles():
 V,_=build();anti=[V.index(tuple(map(neg,p)))for p in V];X=[]
 for i,k in enumerate(anti):
  if i>=k:continue
  u=V[i];b0=next(j for j,q in enumerate(u)if q!=O);T=defaultdict(set)
  for a,b in combinations(range(30),2):
   if i in(a,b)or k in(a,b):continue
   p=V[a];d=tuple(sub(f,e)for e,f in zip(p,V[b]))
   j0=next((j for j in range(3)if mul(d[j],u[b0])!=mul(d[b0],u[j])),None)
   if j0 is None:T['inf'].add((a,b));continue
   v=div(sub(mul(p[b0],u[j0]),mul(p[j0],u[b0])),sub(mul(d[j0],u[b0]),mul(d[b0],u[j0])));point=tuple(add(p[j],mul(v,d[j]))for j in range(3));s=div(point[b0],u[b0])
   if all(mul(s,u[j])==pt for j,pt in enumerate(point))and (sign(v)<0 or sign(sub(v,U))>0):T[s].add((a,b))
  for key,P in T.items():
   if len(P)<3:continue
   P.add((i,k));inv={}
   for a,b in P:assert a not in inv and b not in inv;inv[a]=b;inv[b]=a
   X.append((i,k,inv,key=='inf'))
 assert Counter((len(t)//2,ideal)for _,_,t,ideal in X)=={(5,False):60,(13,True):15}
 return X,anti
def norm(t,m=range(30)):
 a,b,c,d=t;a,b=sorted([tuple(sorted(m[i]for i in u))for u in(a,b)]);c,d=[tuple(sorted(m[i]for i in u))for u in(c,d)]
 if len(c)==len(d):c,d=sorted((c,d))
 return a,b,c,d
def independent_native():
 X,anti=legal_poles();R=Krows();assert all(any(row)for row in R);assert all((all(R[i][u]*R[j][v]==R[j][u]*R[i][v]for u,v in combinations(range(5),2)))==(anti[i]==j) for i,j in combinations(range(30),2))
 out=[set(),set()]
 for (i,j,a,_),(p,q,b,_) in combinations(X,2):
  if i==p:continue
  l={(i,j),(p,q)};light={p,q,i,j};both=(a.keys()&b.keys())-light;boxes=set();trip=set()
  for k in both:
   u=a[k];v=b[k]
   if u==v or u in light or v in light:continue
   trip.add(frozenset([k,u,v]))
   if u in b and v in a and b[u]==a[v]and b[u] not in(*light,k,u,v):boxes.add(frozenset([k,u,v,b[u]]))
  for x in boxes:
   for ix,L in enumerate((trip,boxes)):
    for y in L:
     if not x&y:out[ix].add(norm([(i,j),(p,q),x,y]))
 reps=[];sizes=[]
 for Z in out:
  todo=Z.copy();G0=set()
  while todo:
   t=todo.pop();orb={norm(t,g)for g in G};assert orb<=Z;G0.add(min(orb));todo-=orb
  reps+=sorted(G0);sizes.append((len(Z),len(G0)))
 assert sizes==[(2760,23),(345,13)]
 return reps,sizes
@lru_cache(None)
def rect(d):return catalog(d,'/tmp/ico_gam_dd')[0]
def bit(t):return sum(1<<i for i in t)
def main():
 print('source labelled abstract overcover',placements(),flush=True)
 rows,N=independent_native();print('direct Q(phi) chord/antipode scan',N,flush=True)
 db=json.loads((Odir/'triangle_pencil_candidates.json').read_text());assert set(rows)==set(map(lambda x:tuple(map(tuple,x)),db['T11']+db['T12']))
 files=list((Odir/'triangle_quota').glob('*.json'));assert len(files)==36
 wd={tuple(map(tuple,z['row'])):z for f in files if(z:=json.loads(f.read_text()))};assert set(rows)==wd.keys()
 costs=[]
 for ix,row in enumerate(rows):
  a,b,q,t=row;l=tuple(sorted((*a,*b)));d=tuple(sorted((*l,*q,*t)));z=wd[row];assert z['st']=='strict';w={tuple(E[j]):Fraction(v)for j,v in z['w']};assert all(v>0 for v in w.values())
  # Independently calculate the largest possible charge directly from signed allowed cells and the exact, combinatorial-adjacency second ray enumeration. Don't call menu(), weight() or audit().
  mx=[]
  for cone,yes,no in ((b,(),b),(a,(),a),(l,q,(*l,*t)),(l,t,(*l,*q)),(d,(),(*q,*t))):
   den=bit(no);pos=bit(yes);loads=[]
   for r,c in rect(cone):
    if pos&~c:continue
    loads.append(sum((v for (f,j),v in w.items()if r>>f&1 and c>>j&1 and not den>>j&1),Fraction(0)))
   assert loads;mx.append(max(loads))
  cap=sum(m*v for m,v in zip((2,2,1,1,5),mx));demand=sum(w.values());assert demand>cap;costs.append(demand/cap)
 print('PASS independently rebuilt 75 admissible poles, labelled 23+13 physical orbits, every role envelope via second exact DD and all 36 strict integral-rational quotas. Smallest charge ratio',min(costs),'; NO 4+3+3 six-triple stratum of original native P, unrestricted 11 vs12 not settled.',flush=True)
if __name__=='__main__':main()
