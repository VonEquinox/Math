"""Self-contained exact six-cube audit of zero/five budget, including GF(2) obstructions and native positive witnesses. No search solver, imported lattice, or floating point."""
from pathlib import Path
from itertools import combinations as cb,combinations_with_replacement as cw,product
from collections import Counter
import json
p=Path(__file__).resolve().parent
def point(t):
 r=sum(1<<i for i in t);return r if r<64 else r^127
def hit(c,s):return sum(c[i]for i in range(6)if s>>i&1)==1
def bset(v):return sum(1<<s for s in v)
V=[s for s in range(1,64)if s!=3]; ONE=bset(V)
P2=list(cb(range(2,7),2));T3=list(cb(range(2,7),3));ABT=[(i,*j)for i in(0,1)for j in P2]
def pile(c,E):return sum(hit(c,point(e))for e in E)
D=[];bad2=[];cross=[];rank={}
def reduce(v):
 while v and v.bit_length()in rank:v^=rank[v.bit_length()]
 return v
G=Counter()
for z in cw(range(7),5):
 c=tuple(1-z.count(i)for i in range(7));q=hit(c,3)
 gamma=sum(int(hit(c,3^point((i,))))-int(hit(c,point((i,))))for i in range(7))
 mask=bset([s for s in V if hit(c,s)]);G[q,gamma]+=1
 if not q and gamma==0:
  assert pile(c,P2)==pile(c,T3) and pile(c,ABT)%2==0
  D.append(mask);new=reduce(mask)
  if new:rank[new.bit_length()]=new
 if q and gamma==3:cross.append(mask)
 if not q and gamma==-2:bad2.append(mask)
assert sum(G.values())==462 and len(D)==156 and len(cross)==10 and len(bad2)==50 and len(rank)==44
assert all(reduce(v)==0 for v in D)
print('PASS all unit column gamma',sorted(G.items()),'double rows',len(D),'mod2 rank',len(rank))
def marks(S):
 m=ONE
 for e in S:m^=1<<point(e)
 return m
goods=[];cnt=0
for E in P2:
 for U,W,X in product(P2,P2,T3):
  T=[(0,*U),(1,*W),X]
  if any(sum(i in t for t in T)!=1+(i in E)for i in range(7)):continue
  cnt+=1
  if reduce(marks([E,*T]))==0:goods.append((E,U,W,X))
assert cnt==310 and len(goods)==10
assert all(E==U==W and set(E).isdisjoint(X)for E,U,W,X in goods)
T=[(0,1,2),(0,3,4),(1,5,6)];good1=sum(reduce(marks(T)^u^v)==0 for u in cross for v in bad2)
assert good1==0
print('PASS h=0: all 310 labelled marks, precisely 10 (one orbit) pass F2; h=1: all 500 marked exceptions fail F2')
for k,m in [(12,30),(24,59),(36,88),(48,117),(19,47),(31,76),(43,105),(55,133),(51,124)]:
 d=json.loads((p/f'pair-free-k{k}-m{m}.json').read_text());rows=d['rows']
 assert len(rows)==m and all(len(c)==7 and all(type(x)==int for x in c)and sum(c)==2 for c in rows)
 h=[sum(hit(c,s)for c in rows)for s in range(64)];assert h==d['hits'] and h[0]==0 and min(h[s]for s in V)>=k
 if k==55:assert h[3]==0 and [s for s in V if h[s]!=55]==[12,13,14,15] and max(h)==56
 print('PASS native',k,m,'hole',h[3],dict(sorted(Counter(h[s]for s in V).items())))
# Independently read the original affine 18-plane system at k=7.
d=json.loads((p.parents[1]/'small'/'upper-7-18-affine.json').read_text())
planes=d['hyperplanes'];assert len(planes)==18 and all(z['b']!=0 for z in planes) and all(sum(sum(a*((v>>i)&1)for i,a in enumerate(z['a']))==z['b']for z in planes)>=7 for v in range(1,64));print('PASS native k7 from original 18 affine sheets')
from math import comb
from fractions import Fraction as fr
base=[]
for j in range(1,5):
 y=fr(4*(5-j),30)
 for T in cb(range(2,6),j):
  c=[int(i in T)for i in range(6)];z=60*(fr(1,j)-y)/comb(4,j);assert z.denominator==1;base.extend([c]*int(z))
  for a,b in [(1,-1),(-1,1)]:
   u=c.copy();u[:2]=[a,b];z=60*y/(2*comb(4,j));assert z.denominator==1;base.extend([u]*int(z))
base +=[[1,1,0,0,0,0]]*20
assert len(base)==145 and [sum(hit(c,v)for c in base)for v in range(64)]==[0 if v in(0,3)else 60 for v in range(64)];print('PASS uniform period 60/145 from four strata, literal 64-point integer reconstruction')
