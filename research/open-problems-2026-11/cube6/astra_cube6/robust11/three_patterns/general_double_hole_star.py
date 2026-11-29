"""Find actual plane templates for all sufficiently large side sizes at once. Positive results only; coefficients are raw integer, and the upper bound is algebraically checkable on the two finite triangular boards."""
from pathlib import Path
from itertools import combinations
from math import gcd
from functools import reduce
from fractions import Fraction
from collections import Counter
import json,sys
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
p=Path(__file__).resolve().parent
def star(k):
 return [(a if not e else -a,b,e)for e in range(2)for w in range(1,k)for a in range(w+1)for b in [w-a]]
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
for k in map(int,sys.argv[1:]):
 V=star(k);Vs=V+[(k+1,0,0),(0,k+1,0),(k,5,1),(k+1,3,1)];C={};seen=set()
 for X,Y,Z in combinations(Vs,3):
  a,b,c=cross(sub(X,Y),sub(X,Z));d=a*X[0]+b*X[1]+c*X[2]
  if not d or c==d:continue
  g=reduce(gcd,(abs(a),abs(b),abs(c),abs(d)))*(1 if d>0 else -1);A=(a//g,b//g,c//g,d//g)
  if A in seen:continue
  seen.add(A);M=sum(1<<i for i,(u,v,e)in enumerate(V)if a*u+b*v+c*e==d)
  if M:C[M]=A
 Q=sorted(C,key=int.bit_count,reverse=True);S=[]
 for v in Q:
  if not any(v&z==v for z in S):S.append(v)
 M=np.array([[int(bool(s&(1<<i)))for s in S]for i in range(len(V))]);q=np.array([k-abs(u)-v for u,v,e in V]);print('size',k,len(V),len(S),flush=True)
 D=milp(np.ones(len(S)),integrality=np.ones(len(S)),bounds=Bounds(0,k),constraints=LinearConstraint(M,q,np.inf),options={'time_limit':120})
 if D.x is None:continue
 x=np.rint(D.x).astype(int);R=[C[s]for s,f in zip(S,x)for _ in range(f)];hh=[sum(a*u+b*v+c*e==d for a,b,c,d in R)for u,v,e in V];assert all(h>=g for h,g in zip(hh,q))and all(d>0 and d!=c for a,b,c,d in R);name=p/f'star-template-k{k}.json';name.write_text(json.dumps({'k':k,'sheets':R,'points':V,'hits':hh},separators=(',',':')))
 print('NATIVE strict general k',k,'stars n-1 plus',len(R),'sheets',sorted(Counter(R).items()),flush=True)
