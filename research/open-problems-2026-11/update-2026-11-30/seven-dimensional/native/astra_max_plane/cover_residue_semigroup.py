#!/usr/bin/env python3
"""Exact eventual gap in harmonic-multiplicity hypercube covering, given n and k (no claims on preperiod).
Apéry shortest paths give all exceptional residue counts without scanning denominator d. No third-party packages.
Example: python cover_residue_semigroup.py 22 171953 ; --table 28 emits dimensions and bad-residue counts."""
from math import comb,gcd,lcm
from fractions import Fraction as F
from heapq import heappush,heappop
from functools import lru_cache
def parameters(n):
 L=lcm(*range(1,n+1));H=sum((F(1,s)for s in range(1,n+1)),F());q=[n*comb(n-1,s)for s in range(n)]
 return L,H,q
def apery(coins):
 a=min(coins);d=[None]*a;d[0]=0;pq=[(0,0)]
 while pq:
  x,r=heappop(pq)
  if x!=d[r]:continue
  for c in coins:
   y=x+c;s=(r+c)%a
   if d[s] is None or y<d[s]:d[s]=y;heappush(pq,(y,s))
 assert all(x is not None and x%a==r for r,x in enumerate(d))
 return d
def classify(n,want_apery=True):
 L,H,q=parameters(n);g=L//H.denominator;cs=sorted({L//b for b in q});a=cs[0];D=apery(cs)
 h=gcd(g,a);step=a//h;inv=pow(g//h,-1,step) if step>1 else 0;nb=top=0
 for r,x in enumerate(D):
  if r%h:continue
  j=r//h*inv%step if step>1 else 0
  if j==0:j=step
  maxj=(x-1)//g
  if j<=maxj:
   ct=(maxj-j)//step+1;nb+=ct;top=max(top,j+step*(ct-1))
 assert top<H.denominator
 ans=dict(n=n,harmonic=str(H),L=L,g=g,least_coin=a,eventual_gap_classes=nb,largest_gap_slack_index=top,common_denominator=H.denominator)
 return (ans,D,cs) if want_apery else ans
def gap(n,k):
 a,D,cs=classify(n);H=F(a['harmonic']);m=-(-H.numerator*k//H.denominator);u=(a['L']*(m-k*H));assert u.denominator==1;u=int(u)
 return m+(u<D[u%min(cs)])
def finite_dims(N):
 L=T=1;exceptions=[];valid=[];outside=[]
 for n in range(1,N+1):
  if n>1:
   L1=lcm(L,n);T=T*(L1//L)+L1//n;L=L1
  g=gcd(T,L);d=L//g;q=n*comb(n-1,(n-1)//2)
  if d<=q:
   cs=[L//(n*comb(n-1,s))for s in range(n)];v=[True]+[False]*g
   for x in range(1,g+1):v[x]=any(x>=c and v[x-c]for c in cs)
   exceptions.append((n,g,min(cs),v[g]));(valid if v[g]else outside).append(n)
 return exceptions,valid,outside
if __name__=='__main__':
 import sys,json
 if sys.argv[1]=='--table':
  for n in range(1,int(sys.argv[2])+1):print(json.dumps(classify(n,False)),flush=True)
 elif sys.argv[1]=='--finite':print(finite_dims(int(sys.argv[2])))
 else:print(gap(int(sys.argv[1]),int(sys.argv[2])))
