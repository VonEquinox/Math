"""No LP, SymPy, or layer-DP. In each native B-subset use binary-reflected Gray enumeration to count actual subset-sum hits, then average over the distinguished pair and compare exact rational coverages."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
import json,sys
p=Path(__file__).resolve().parent;q=json.loads((p/'first-slope-3-20.json').read_text())
for ns,z in q.items():
 n=int(ns);b=n-1;data=z['multiplicities'];S=[F(0)for i in range(b+1)];T=[F(0)for i in range(b+1)];mass=F(0)
 for c,w in data:
  w=F(w);assert w>0 and len(c)==n+1 and sum(c)==2 and max(c)<=1 and all(type(i)==int for i in c);mass+=w;a,aa=c[:2];cc=c[2:];x=[0]*(b+1);y=[0]*(b+1)
  v=0;card=0;old=0
  for k in range(1<<b):
   if k:
    nx=k^(k>>1);bit=nx^old;idx=bit.bit_length()-1;d=1 if nx&bit else-1;v+=d*cc[idx];card+=d;old=nx
   x[card]+=(v==1);y[card]+=int(v+a==1)+int(v+aa==1)
  for j in range(b+1):
   S[j]+=w*x[j]/comb(b,j);T[j]+=w*y[j]/(2*comb(b,j))
 assert S==[0]+[1]*(b-1)+[2]and T==[1]*(b+1)
 assert mass==sum((F(1,j)for j in range(1,n+1)),F(0))+F(1,n*(n-1))
 print('dimension',n,'exact raw native orbit checks, t=2, mass',mass,'support blocks',len(data),flush=True)
assert set(map(int,q))==set(range(3,21));print('PASS without optimizer: harmonic price linear segment ends exactly at demand twice normal in every n=3,...,20. Endpoint impossibility beyond 2 is analytic, and 0 endpoint uses the all-dimensional puncture formula.')
