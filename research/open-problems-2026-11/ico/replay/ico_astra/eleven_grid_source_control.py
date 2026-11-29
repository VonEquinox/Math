"""Positive control / exact test for eleven projective source rays and ten collinear triples. Build a 3x3 positive circuit trade and adjoin two exact rational intersections. This produces a signed-source chart only, never an 11-vertex geometric outer. Screen the five-dimensional section capacity, native positive circuits and local-ten requirement before reporting a control."""
from itertools import combinations,product
from math import gcd
from pathlib import Path
from collections import Counter
def add(*v):return tuple(sum(t)for t in zip(*v))
def neg(v):return tuple(-u for u in v)
def cx(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def no(a):
 d=gcd(*a);return tuple(u//d for u in a)if d else(a)
def pr(a):
 a=no(a);return a if next((u for u in a if u),1)>0 else neg(a)
def det(a,b,c):return dot(cx(a,b),c)
def sign(x):return int(x>0)-int(x<0)
def three(a,b,c):
 n=cx(a,b)
 if dot(n,c):return 0
 t=(dot(cx(b,c),n),dot(cx(c,a),n),dot(n,n));return 1 if min(t)>0 else -1
def extends(V):
 pp={pr(cx(a,b)):[]for a,b in combinations(V,2)}
 for i,j in combinations(range(len(V)),2):pp[pr(cx(V[i],V[j]))].append((i,j))
 old={pr(v)for v in V};todo=set()
 for a,b in combinations(pp,2):
  p=pr(cx(a,b))
  if p in old or p in todo:continue
  todo.add(p);test=[e for n,E in pp.items()if dot(n,p)==0 for e in E]
  if len(test)!=2:continue
  for w in(p,neg(p)):
   if all(three(V[i],V[j],w)==1 for i,j in test):yield w

def evaluate(V):
 tri=[];ct=[]
 for e in combinations(range(len(V)),3):
  k=three(*(V[j]for j in e))
  if k:tri.append((e,k))
 for e in combinations(range(len(V)),4):
  x=[((-1)**k)*det(*(V[j]for j in e if j!=i))for k,i in enumerate(e)]
  if min(x)>0 or max(x)<0:ct.append(e)
 pmin=10000
 for a,b in combinations(V,2):
  n=cx(a,b);v=[sign(dot(n,p))for p in V];pmin=min(pmin,v.count(0)+v.count(1)*v.count(-1))
 return tri,ct,pmin
def go():
 A,B,C=(1,0,0),(0,1,0),(0,0,1)
 for D in product(range(-6,7),repeat=3):
  V=[A,B,neg(add(A,B)),C,D,neg(add(C,D)),neg(add(A,C)),neg(add(B,D)),add(A,B,C,D)]
  if len({pr(v)for v in V})<9 or (0,0,0)in V:continue
  V=list(map(no,V));tt,cc,m=evaluate(V)
  if len(tt)!=6 or min(v for e,v in tt)<0:continue
  for t in extends(V):
   for s in extends(V+[t]):
    Z=V+[t,s];tt,cc,m=evaluate(Z);assert len(tt)==10 and all(k==1 for e,k in tt)
    if len(cc)+len(tt)<30 or m<12:continue
    print('PASS rational positive source-control with exactly ten positive collinear triples, width-11 source points (NOT an actual outer), N=',len(tt)+len(cc),'all 55 source-generated plane preimage cap min',m,'rays',Z,'short',tt,flush=True);return
 print('no rational source control found in fixed D family',flush=True)
if __name__=='__main__':go()
