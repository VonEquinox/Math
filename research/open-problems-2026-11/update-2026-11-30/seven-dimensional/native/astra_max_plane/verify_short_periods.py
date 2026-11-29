"""Exact first harmonic-equality period certificates n=7,8. Stdlib only; no search or signed deduction.
The 8D certificate input consists of SEVEN tuples only: generate 128 nonbinary planes, reconstruct
integer binary counts by Boolean Möbius inversion, then recompute the complete real-incidence vector."""
from itertools import product
from collections import Counter
from fractions import Fraction
from math import comb
from pathlib import Path
import json
GEN=[
(-2,0,1,1,0,1,1,1),(-2,0,1,1,1,1,0,1),
(-1,-1,1,1,1,1,0,1),(-2,-1,1,1,1,1,0,1),
(-2,1,-1,0,1,1,0,1),(-3,1,1,1,0,1,0,1),
(-2,-1,1,1,0,0,1,1)]
def orbit(v):
 pairs=tuple(v[2*i:2*i+2]for i in range(4));out=set()
 for f in product((0,1),repeat=4):
  q=tuple(u[::-1]if z else u for u,z in zip(pairs,f))
  for s in range(4):out.add(sum(q[s:]+q[:s],()))
 return out
def values(normals,n):
 return [sum(ct for v,ct in normals.items()if sum(a for j,a in enumerate(v)if s>>j&1)==1)for s in range(1<<n)]
def eight():
 n=8;k=280;N=1<<n;orbs=list(map(orbit,GEN));Q=set.union(*orbs);assert len(Q)==sum(map(len,orbs))==128;H=Counter({x:1 for x in Q});res=[(k if s else 0)-x for s,x in enumerate(values(H,n))]
 for i in range(n):
  for s in range(N):
   if s>>i&1:res[s]-=res[s^(1<<i)]
 for s in range(1,N):
  t=s.bit_count();assert res[s]%t==0;res[s]=res[s]//t*(-1)**(t-1)
 for i in range(n):
  for s in range(1,N):
   if not s>>i&1:res[s]-=res[s|(1<<i)]
 stat=[]
 for t in range(1,n+1):
  v=[res[s]for s in range(1,N)if s.bit_count()==t];assert min(v)>=0;stat.append((t,min(v),max(v),sum(v),sum(bool(x)for x in v)))
 for s in range(1,N):
  if res[s]:H[tuple(s>>j&1 for j in range(n))]+=res[s]
 assert len(H)==291 and sum(H.values())==761 and values(H,n)==[0]+[280]*255
 print('8D seven orbit lengths',list(map(len,orbs)), 'binary (layer,min,max,total,distinct)',stat)
 print('8D original 256 points:',Counter(values(H,n)),'total',sum(H.values()),'different',len(H))
 return H
if __name__=='__main__':
 base=Path(__file__).parent;H=eight();c=json.loads((base/'certificate_examples/first_period_n8_k280.json').read_text());assert Counter({tuple(x['normal']):x['multiplicity']for x in c['planes']})==H
 c=json.loads((base/'certificate_examples/first_period_n7_k140.json').read_text());H=Counter({tuple(x['normal']):x['multiplicity']for x in c['planes']});assert values(H,7)==[0]+[140]*127 and sum(H.values())==363
 print('7D original 128 points:',Counter(values(H,7)),'total',sum(H.values()),'different',len(H))
