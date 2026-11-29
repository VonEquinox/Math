"""Exact finite marked-pair joint price test. Only if extrema >=1 for the tested dimension; no all-n extrapolation."""
from pathlib import Path
from itertools import combinations
from collections import Counter,defaultdict
from math import comb,lcm
from fractions import Fraction as F
import sys
for ss in sys.argv[1:]:
 n=int(ss);q=Path('astra_clifton4')/f'real_orbits{n}.tsv';G=set()
 for l in q.read_text().splitlines():
  d,*a,_=map(int,l.split());G.add((d,tuple(sorted(a+[2*d-sum(a)]))))
 stats=defaultdict(list)
 for d,c in G:
  h=Counter(c);nu=sum(min(a,h[d-u])for u,a in list(h.items())if u<d-u and u!=0)+ (h[d//2]//2 if d%2==0 else 0)
  if not nu:continue
  w=sum(F(sum(sum(c[i]for i in S)==d for S in combinations(range(n),k)),k*comb(n,k))for k in range(1,n+1));stats[nu].append((n*(1-w),d,c))
 print(n,[(k,len(v),min(v))for k,v in stats.items()]);print(n,'optimal coefficient for these true maximal normals',min(a/k for k,v in stats.items()for a,*_ in v))
