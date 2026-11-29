from pathlib import Path
from itertools import combinations
from math import comb
from fractions import Fraction as F
from collections import Counter
import sys,json
p=Path(__file__).resolve().parent;N=int(sys.argv[1])if len(sys.argv)>1 else 16
data=json.loads((p/f'double-unit-punctures-through{N}.json').read_text());ncase=0
for n in range(2,N+1):
 for a in range(1,(n+1)//2+1):
  b=n+1-a;items=data[f'{n},{a}'];weights=[];rows=[]
  for (A,B),v in items:
   assert len(A)==a and len(B)==b and sum(A+B)==2 and max(A+B)<=1
   assert (sum(A)==0 and min(A)>=-1)or(sum(B)==0 and min(B)>=-1);v=F(v);assert v>0;weights.append(v);rows.append((A,B))
  assert sum(weights)==sum(F(1,j)for j in range(1,n+1))-F(1,a*comb(n,a))
  # Fresh literal subset enumeration for each coefficient multiset, not solver polynomial code.
  tables=[]
  for A,B in rows:
   def allcnt(c):return [Counter(sum(c[l]for l in sel)for sel in combinations(range(len(c)),j))for j in range(len(c)+1)]
   tables.append((allcnt(A),allcnt(B)))
  for i in range(a+1):
   for j in range(b+1):
    t=sum(w*sum(m*d[j][1-u]for u,m in c[i].items())for w,(c,d)in zip(weights,tables));expected=0 if i in(0,a)and j in(0,b)else comb(a,i)*comb(b,j);assert t==expected,(n,a,i,j,t,expected)
  ncase+=1
print('PASS all',ncase,'distinct hole types from dimensions 2..',N,'using independently enumerated literal subsets, all rational weights nonnegative, all native orbit equalities including both holes.')
