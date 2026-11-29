"""Native all-vertex verifier, no generators/solvers/varying center logic/third-party modules.
The only mathematical lower lemma used is that all plane deficits belong to the vertex coin semigroup.
Can replace this by the published 1/n stability gap, see documentation.
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from math import lcm,comb
import json
def run(n,root):
 J=json.loads((root/('two_tight_native_n%d.json'%n)).read_text());L=lcm(*range(1,n+1));Q=[j*comb(n,j)for j in range(1,n+1)];assert J['L']==L and all(L%q==0 for q in Q);points=[tuple(i for i in range(n)if s>>i&1) for s in range(1,1<<n)]
 normals=J['normals'];assert len({tuple(c)for c in normals})==len(normals)and all(len(c)==n and all(type(a)is int for a in c)and max(c)<=1 and min(c[:2])>=0 and sum(a<0 for a in c)<=1 and sum(c)>=1 for c in normals)
 hits=[[i for i,S in enumerate(points)if sum(c[j]for j in S)==1]for c in normals]
 H=sum(F(1,j)for j in range(1,n+1));reachable=[False]*(2*L+1);reachable[0]=True
 for c in sorted({L//q for q in Q}):
  for j in range(c,len(reachable)):reachable[j]|=reachable[j-c]
 residues=set()
 for case in J['cases']:
  k,m=case['k'],case['m'];ref=(-k*H*L)%L;assert ref.denominator==1;ref=int(ref);sl=ref if reachable[ref] else ref+L
  assert reachable[sl] and F(m)-k*H==F(sl,L) and m==sum(case['mult'].values())
  assert k%L not in residues;residues.add(k%L)
  y=[0]*len(points);d=[0]*n
  for j,h in case['mult'].items():
   j=int(j);assert 0<=j<len(normals)and type(h)is int and h>0
   for i in hits[j]:y[i]+=h
   for r,a in enumerate(normals[j]):d[r]+=h*(a!=0)
  assert min(y)==k and d[0]==d[1]==k and {str(i+1):v-k for i,v in enumerate(y)if v!=k}==case['excess']
 assert residues==set(range(L))
 # Independent real, exact, all-tight period: all binary A with multiplicity L/q[|A|].
 rows=[0]*len(points);per_m=0
 for S in points:
  x=L//Q[len(S)-1];per_m+=x
  for h,T in enumerate(points):
   if len(set(S)&set(T))==1:rows[h]+=x
 assert set(rows)=={L}and per_m==L*H
 bound=max(c['k']for c in J['cases'])-L+1
 print('n=%d: all %d residues, %d real native rows, tight(1,2), L-period, same optimum: PASS, k >= %d'%(n,L,len(points),bound))
 return bound
if __name__=='__main__':
 pos=Path(__file__).parent/'certificate_examples'
 for n in range(3,7):run(n,pos)
