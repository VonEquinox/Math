"""Check every labelled maximal real trace belongs to one of the 243 projective shapes; verify the weight-one catalogue and gap directly, rather than relying only on a literature theorem."""
from pathlib import Path
from itertools import permutations,combinations_with_replacement
from collections import Counter
from math import factorial
p=Path(__file__).resolve().parent.parent;sh=set();num6=0
for line in (p/'data/real_orbits6.tsv').open():
 d,*c,mask=map(int,line.split());assert d>0 and len(c)==6;c.append(2*d-sum(c));sh.add((d,tuple(sorted(c))));num6+=1
V=[s for s in range(128)if s.bit_count()in(1,2,3)];L=Counter();uni=set()
for d,c in sh:
 I=[v for v in V if sum(c[j]for j in range(7)if v>>j&1)==d];cost=60-sum((0,10,2,1)[v.bit_count()]for v in I);assert cost==0 or cost>=12
 n=factorial(7)
 for m in Counter(c).values():n//=factorial(m)
 L[cost]+=n
 if not cost:
  assert d==1 and sum(c)==2 and max(c)==1;uni.update(permutations(c))
target={tuple(1-z.count(i)for i in range(7))for z in combinations_with_replacement(range(7),5)};assert uni==target and len(sh)==243 and L[0]==462 and sum(L.values())==223559 and min(i for i in L if i)>0
print('PASS',num6,'coordinate-permutation classes,',len(sh),'full projective-permutation shapes,',sum(L.values()),'labelled real maximal traces. Weight-one is exactly the 462 integral composition rows; smallest positive loss',min(i for i in L if i))
