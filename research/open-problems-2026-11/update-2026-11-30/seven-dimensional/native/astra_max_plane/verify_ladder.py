"""Exact, independent permutation test of the two first-ladder identities; integer normals scaled by d."""
from fractions import Fraction as Q
from math import factorial
from itertools import permutations,combinations
from collections import Counter
import random

def check(vals,d):
 n=len(vals);f=factorial(n);w=Q(0)
 for k in range(1,n+1):
  w+=Q(sum(sum(s)==d for s in combinations(vals,k))*factorial(k-1)*factorial(n-k),f)
 ladder=Q(0);good=0;nonint=0;both=0;dist=Counter();weight=Counter(vals)
 # With repeated labels, permutations(vals) correctly repeats equal numerical words, preserving their label multiplicities.
 for v in permutations(vals):
  heights=[];x=0
  for a in v:x+=a;heights.append(x)
  u=next((i+1 for i,z in enumerate(heights) if z>0),0);x=0;b=0;V=None
  for a in reversed(v):
   b+=1;x+=a
   if x<=0:V=x;break
  U=heights[u-1] if u else None
  if U is not None and V is not None:assert u+b<=n;both+=1
  if U is not None:dist[U]+=1
  if V is not None:dist[V]+=1
  if U is not None and V is not None:dist[U+V]-=1
  top=0;record=0
  for z in heights:
   if z>top:
    top=z;record+=1
    if z==d:ladder+=Q(1,record);break
    if z>d:break
  good+=U==d
  nonint+=int(U is not None and U%d!=0)+int(V is not None and V%d!=0 and U!=d)
 assert w==ladder/f
 assert all(dist[x]*n==weight[x]*f for x in set(dist)|set(weight)),(vals,d,dist,weight)
 t=sum(v%d!=0 for v in vals)
 assert Q(t,n)<=Q(nonint,f)<=2*(1-Q(good,f))<=4*(1-w),(vals,d,w,t)
 return f,both

def main():
 rng=random.Random(1252808);nseq=nperm=nboth=0
 for n in range(1,8):
  for k in range(35):
   d=rng.randrange(1,6);vals=[rng.randint(-7,8) for _ in range(n)];f,b=check(vals,d);nseq+=1;nperm+=f;nboth+=b
 for n in range(2,8):
  for v in [tuple([1]*n),tuple([-1]*(n-1)+[7]),tuple([3,1]+[0]*(n-2)),tuple([-2,2]+[1]*(n-2))]:f,b=check(v,2);nseq+=1;nperm+=f;nboth+=b
 print('labelled samples',nseq,'permutations',nperm,'two simultaneous first ladders',nboth,'all exact probability identities PASS')
if __name__=='__main__':main()
