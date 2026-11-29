"""Enumerate ordered nonunit families modulo S7; equal-type order duplicates harmless."""
from collections import Counter
from fractions import Fraction
from itertools import permutations,combinations_with_replacement
from pathlib import Path
import csv,sys
I=tuple(range(7));ps=list(permutations(I))
types=set()
for x in csv.DictReader((Path(__file__).resolve().parent.parent/'orbits_n6.csv').open()):
    D=int(x['positive_denominator']);a=list(map(int,x['sorted_numerators'].split()));w=Fraction(x['weight_num'])/int(x['weight_den'])
    c=60*(1-w);assert c.denominator==1
    if 1<=c<=30:types.add((int(c),D,tuple(sorted(a+[2*D-sum(a)]))))
T=sorted(types);n=int(sys.argv[1]);budmin=int(sys.argv[2]);budmax=int(sys.argv[3])
if n==1:
 for c,d,a in T:
    if budmin<=30-c<=budmax:print(30-c,1,d,*a)
else:
 for (c,d,a),(c2,d2,a2) in combinations_with_replacement(T,2):
    if not budmin<=30-c-c2<=budmax:continue
    sg=[p for p in ps if all(a[i]==a[j] for i,j in enumerate(p))]
    orb=set(permutations(a2))
    while orb:
      u=min(orb);orb.difference_update({tuple(u[j] for j in p) for p in sg})
      print(30-c-c2,2,d,*a,d2,*u)
