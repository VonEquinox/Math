"""Exploratory only, for unrestricted all-label hyperedge packing at coefficient 1/n. The proven all-label matching/simple-chart results are independent."""
from itertools import combinations
from collections import Counter
from pathlib import Path
from fractions import Fraction as F
from math import comb
from scipy.optimize import linprog
import numpy as np
for n in (5,6):
 G=set()
 for l in Path(f'astra_clifton4/real_orbits{n}.tsv').read_text().splitlines():
  d,*s,_=map(int,l.split());c=tuple(sorted(s+[2*d-sum(s)]));G.add((d,c))
 for d,c in G:
  if any(x%d==0 for x in c):continue
  H=[s for s in range(1,1<<(n+1))if sum(c[i]for i in range(n+1)if s>>i&1)==d and s.bit_count()>=2]
  w=sum(F(1,s.bit_count()*comb(n,s.bit_count()))for s in H if s<1<<n)
  if w<=1-F(n+1,2*n):continue
  A=np.array([[s>>i&1 for s in H]for i in range(n+1)],int);z=linprog([-1]*len(H),A_ub=A,b_ub=np.ones(n+1),bounds=(0,None));x=F(-z.fun).limit_denominator(10000)
  print(n,d,c,w,'packing',x,'budget',n*(1-w),'fails',x>n*(1-w))
