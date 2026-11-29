from pathlib import Path
from itertools import permutations,product
from fractions import Fraction as F
import json
p=Path(__file__).resolve().parent
for k in (1,2,3):
 V=list(product((0,1),repeat=6));U=[(x,j)for j,x in enumerate(V)];zero=tuple([0]*6);mark=tuple([1]*k+[0]*(6-k));mass={x:F(0)for x in V};total=F(0);rows=json.loads((p/f'fractional-exact-hole-{k}.json').read_text())
 for r in rows:
  c=r['coeff'];assert r['rhs']==1 and len(c)==7 and all(type(i)==int and i<=1 for i in c)and sum(c)==2
  b=F(r['total_on_orbit']);assert b>0;orb=set(a+d for a in permutations(c[:k])for d in permutations(c[k:]));u=b/len(orb);total+=b
  for a in orb:
   for x in V:
    if sum(xx*t for xx,t in zip(x,a))==1:mass[x]+=u
 assert mass[zero]==mass[mark]==0 and all(h==1 for x,h in mass.items()if x not in(zero,mark));assert total==F(49,20)-F((0,10,2,1)[k],60);print(k,'native 64 exact,',len(rows),'nonzero orbit weights, optimal fractional weight',total)
print('PASS 3 signed-point classes; all 63 marked choices by augmented-label relabeling.')
