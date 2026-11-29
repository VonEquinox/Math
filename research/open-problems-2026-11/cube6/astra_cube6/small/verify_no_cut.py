from pathlib import Path
from itertools import combinations
import csv
from collections import Counter
p=Path(__file__).resolve().parent
qS=[s for j in [1,2,3] for s in combinations(range(7),j)]
data=list(csv.DictReader((p.parents[1]/'astra_max_plane/orbits_n6.csv').open()));assert sum(int(row['labeled_orbit_size']) for row in data)==223559
reps={}
for row in data:
 d=int(row['positive_denominator']);v=list(map(int,row['sorted_numerators'].split()));a=tuple(sorted(v+[2*d-sum(v)]))
 if (d,a) in reps:continue
 H=[s for s in qS if sum(a[i] for i in s)==d];c=Counter(map(len,H));mass=sum(c.values());w=5*c[1]+c[2]+3*c[3]
 if a.count(d)==2 and a.count(0)==5:
  assert mass==32;continue
 assert mass<=24 and w<=60
 if mass<12 or w<44:continue
 co={n:[sum((-1)**sum(i in s for i in t) for s in H) for t in combinations(range(7),n)] for n in [4,6]}
 if mass==24:assert not any(co[6]) and sorted(abs(x) for x in co[4])==[0]*34+[24]
 if mass==20:assert not any(x%20 for x in co[6])
 if mass==15:assert max(map(abs,co[6]))==15
 if mass==12:assert set(co[6])!={-4}
 reps[d,a]=mass
assert Counter(reps.values())==Counter({24:2,20:2,15:3,12:1})
print('PASS: full 223559-plane catalogue; eight slopes survive the no-cut branch, Fourier restrictions verified.')
