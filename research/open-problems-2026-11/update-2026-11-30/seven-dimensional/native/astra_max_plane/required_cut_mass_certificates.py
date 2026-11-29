"""Exact all-dimensional phase threshold for minimum cut mass in a harmonic-optimal cube cover.
No optimizers, imported tables, external catalogs or floating point. Rational dual identities and native subset sums."""
from itertools import combinations
from fractions import Fraction as F
from math import comb,factorial,prod,lcm
from collections import Counter
from pathlib import Path
def partitions(s,limit=None):
 if not s:
  yield ();return
 for i in range(min(limit or s,s),0,-1):
  for t in partitions(s-i,i):yield(i,)+t
def expand(N,b):return tuple([1-v for v in b]+[1]*(N-len(b)))
def sig(N,b):
 a=expand(N,b)
 return tuple(F(sum(sum(a[i]for i in p)==1 for p in combinations(range(N),t)),comb(N,t))for t in range(1,N//2+1))
def f(x):return F(x)
data={
 1:(['1'],[((),'1')]),
 2:(['3/2'],[((1,),'3/2')]),
 3:(['0','3/2'],[((2,),'1/3'),((1,1),'3/2')]),
 4:(['-5/4','5/2'],[((2,1),'5/6'),((1,1,1),'5/4')]),
 5:(['-9/5','3/4','2'],[((2,2),'1/10'),((2,1,1),'37/30'),((1,1,1,1),'19/20')]),
 6:(['-7/4','-21/20','7/2'],[((2,2,1),'7/20'),((2,1,1,1),'7/5'),((1,1,1,1,1),'7/10')]),
 7:(['-80/49','-41/21','40/21','15/7'],[((3,3),'97/588'),((2,2,2),'139/1470'),((2,1,1,1,1),'275/147'),((1,1,1,1,1,1),'68/147')]),
 8:(['-855/664','-441/166','105/166','1197/332'],[((4,3),'285/1162'),((2,2,2,1),'33/415'),((2,1,1,1,1,1),'697/332'),((1,1,1,1,1,1,1),'195/664')]),
 9:(['-140/111','-60/37','-95/37','140/37','336/185'],[((5,3),'4507/31080'),((4,4),'793/7770'),((4,3,1),'83/777'),((2,1,1,1,1,1,1),'3872/1665'),((1,1,1,1,1,1,1,1),'83/555')]),
 10:(['0']*5,[((5,3,1),'1375/16464'),((4,4,1),'11231/41160'),((3,3,3),'55/784'),((2,2,2,2,1),'473/17640'),((2,1,1,1,1,1,1,1),'4367/1764')])}
def go():
 for n,(d,W)in data.items():
  N=n+1;b0=(1,)*(n-1);D=tuple(map(F,d));B=list(partitions(n-1));A={b:sig(N,b)for b in B};
  assert all(sum(y*u for y,u in zip(D,A[b]))<=int(b==b0)for b in B)
  P={b:F(c)for b,c in W};assert all(v>0 for v in P.values())
  assert all(sum(c*A[b][i]for b,c in P.items())==1 for i in range(N//2))
  assert sum(P.values())==sum(F(1,j)for j in range(1,N))and P.get(b0,0)==sum(D)
  M=lcm(*[(v*prod(factorial(y)for y in Counter(expand(N,b)).values())/factorial(N)).denominator for b,v in P.items()])
  print('n',n,'all unit types',len(B),'sharp forced cut mass',sum(D),'one fully symmetric achieving integer k',M)
if __name__=='__main__':go()
