"""Independent, exact, integer/rational replay of the dimension transitions; grouped DEFICITS, never an LP."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb,lcm
from pathlib import Path
import json,sys
P=Path(__file__).parent
def parts(n,v=1):
 # Distinct ascending recursion, independent of original descending generator.
 if n==0:yield ();return
 for x in range(v,n+1):
  if n-x!=0 and n-x<x:continue
  for y in parts(n-x,x):yield(x,)+y
def profile(N,b):
 """H_{t}=number of t-sets having selected deficit sum t−1."""
 m=N//2;cnt=Counter(b);res={(0,0):1}
 for size,n in cnt.items():
  prev=res;res={}
  for (s,t),v in prev.items():
   for j in range(min(n,m-s,(m-1-t)//size)+1):
    key=s+j,t+j*size;res[key]=res.get(key,0)+v*comb(n,j)
 z=N-len(b)
 return [sum(d*comb(z,t-j)for (j,u),d in res.items()if u==t-1 and 0<=t-j<=z)for t in range(1,m+1)]
def go(f):
 Q=json.loads(Path(f).read_text());N=Q['N'];h=Q['smin'];m=N//2;D=[comb(N,t)for t in range(1,m+1)];H=sum(F(1,t)for t in range(1,N));l=lcm(*D)
 if Q['mode']=='yes':
  y=[F(0)for t in D];W=0
  for b,v in Q['weights']:
   assert all(type(i)is int and i>0 for i in b)and sum(b)==N-2 and N-b.count(1)>=h;c=F(v);assert c>0;W+=c
   for i,s in enumerate(profile(N,b)):y[i]+=c*F(s,D[i])
  assert all(k==1 for k in y)and W==H
  print('YES: native dimension',N-1,'all supports ≥',h,'exact',m,'layers; rational full orbits',len(Q['weights']),'mass',W)
 else:
  wt=Q['weights'];assert len(wt)==m and all(type(v)is int for v in wt);scaled=[(l//d)*v for d,v in zip(D,wt)];M=0;ct=0
  for b in parts(N-2):
   if N-b.count(1)<h:continue
   cols=profile(N,b);M=max(M,sum(x*y for x,y in zip(cols,scaled)));ct+=1
  assert M>0 and (l*sum(wt))*H.denominator>M*H.numerator
  print('NO: native dimension',N-1,'all supports ≥',h,'types',ct,'exact separating gap',F(l*sum(wt),M)-H)
if __name__=='__main__':
 if len(sys.argv)==1:
  Q=[P/'certificate_examples/sparsity_N23_s5_no.json',P/'certificate_examples/sparsity_N24_s6_yes.json']
 else:Q=sys.argv[1:]
 for path in Q:go(path)
