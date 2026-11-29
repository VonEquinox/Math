from pathlib import Path
from json import loads
from fractions import Fraction as F
from itertools import combinations
p=Path(__file__).resolve().parent;H=[list(map(int,l.split()[1:]))for l in(p.parent.parent/'height_spectrum/h5.txt').read_text().splitlines()[1:]];x=loads((p/'h5-fractional-monotone-exact.json').read_text());a=x['primal_multiplier'];R=x['true_rows'];assert all(sum(r)==2 and max(r)==1 and n>0 and isinstance(n,int)for r,n in R);assert sum(n for r,n in R)==32*a
q=(0,1);seen=[]
for v in range(128):
 u=tuple(i for i in range(7)if v>>i&1);s=tuple(i for i in range(7)if not(v>>i&1))if len(u)>3 else u;h=F(sum(n for r,n in R if sum(r[i]for i in u)==1),a);v0=sum(sum(r[i]for i in u)==1 for r in H)
 if len(s)==0:assert h==0
 elif s==q:assert h==F(29,2)
 elif len(s)==3:assert h==13<=v0
 else:assert h==v0
 assert h>=13 or not s
 if len(u)<=3:seen.append(h)
assert seen.count(F(29,2))==1 and len(seen)==64
print('PASS original 128 labelled subsets, all seven units and twenty unmarked pairs fixed, all 35 triples exactly13, marked pair 29/2, total32; nonnegative true directions',len(R),'denominator',a)
