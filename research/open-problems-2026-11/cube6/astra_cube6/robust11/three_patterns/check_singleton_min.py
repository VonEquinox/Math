"""Native upper construction; lower is ceil(11 H5) via restricting to the coordinate-0 facet."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from itertools import product
import sys,json
p=Path(__file__).resolve().parent;rows=json.loads((p.parents[1]/'small'/'five-small-witnesses.json').read_text())['11'];assert sum(w for d,a,w in rows)==26
# q = e6. Completely ignore coordinate 6 in each lifted plane; both old origins therefore unhit.
m={};lo=F(137,60)*11;assert 25<lo<26
for xx in product((0,1),repeat=6):
 m[xx]=sum(w for d,a,w in rows if sum(x*c for x,c in zip(xx,a))==d)
zero=(0,)*6;q=(0,)*5+(1,);assert m[zero]==m[q]==0 and min(h for u,h in m.items()if u not in(zero,q))>=11
print('PASS singleton puncture exact: original five-dimensional harmonic lower',lo,'rounds to 26; native integer 26-plane cylinder, histogram excluding both holes',dict(Counter(h for u,h in m.items()if u not in(zero,q))))
