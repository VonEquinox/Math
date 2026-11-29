"""Stock-Python, independently reconstruct EVERY integral column of no-cut S11 problem and all point equations.
Only exact dot products for fan certificate; --export PATH also writes an independently validated accelerator for C++."""
from pathlib import Path
import json,sys
from math import factorial,comb,prod
from collections import Counter
from itertools import combinations
from fractions import Fraction as F
from required_cut_mass_certificates import expand,partitions
P=Path(__file__).parent/'certificate_examples'
def go(out=None):
 J=json.loads((P/'ten_cutless_fan.json').read_text());order=list(map(tuple,J['order']));A=J['columns'];K=2520;lt=[t*(11-t)for t in range(1,6)];Y=[K//v for v in lt]
 assert len(A)==len(order)==29 and set(order)=={b for b in partitions(9)if max(b)>1} and Y==J['Y']
 for b,c in zip(order,A):
  a=expand(11,b);o=factorial(11)//prod(factorial(z)for z in Counter(a).values());v=[sum(sum(a[i]for i in s)==1 for s in combinations(range(11),t))for t in range(1,6)]
  assert [F(n*o,comb(11,t)*w)for t,(n,w)in enumerate(zip(v,lt),1)]==c
  assert all(z>=0 for z in c)and sum(c)
 n=len(A);FF=J['facets'];assert len(FF)==n-4
 for i,Fan in enumerate(FF):
  assert all(sum(p*q for p,q in zip(u,v))>=0 for u in Fan for v in A[i:])
 den=J['den'];inv=J['inv'];assert all(sum(u*v for u,v in zip(row,col))==den*(i==j)for i,row in enumerate(inv)for j,col in enumerate(A[-5:]))
 G=json.loads((P/'cutless10_full_generators.json').read_text());assert set(map(int,G))=={13,16,17,*range(19,32)}
 for q,V in G.items():
  q=int(q);h=[0]*5;m=0
  for b,x in V:
   assert type(x)is int and x>0;a=expand(11,b);assert all(v<=1 for v in a)and sum(a)==2 and sum(v!=0 for v in a)>2
   o=factorial(11)//prod(factorial(v)for v in Counter(a).values());m+=x*o
   for t in range(1,6):
    w=sum(sum(a[i]for i in s)==1 for s in combinations(range(11),t));assert w*o%comb(11,t)==0;h[t-1]+=x*(w*o//comb(11,t))
  assert h==[2520*q]*5 and m==7381*q
 print('ALL 29 literal orbit columns and all integral pruning halfspaces checked; genuine positive full-S11 systems q=13,16,17 and 19..31, all native nonzero point orbits.')
 if out:
  with open(out,'w')as f:
   print(n,*Y,file=f)
   for row in A:print(*row,file=f)
   for Fan in FF:
    print(len(Fan),file=f)
    for u in Fan:print(*u,file=f)
   print(den,file=f)
   for row in inv:print(*row,file=f)
if __name__=='__main__':go(sys.argv[1]if len(sys.argv)>1 else None)
