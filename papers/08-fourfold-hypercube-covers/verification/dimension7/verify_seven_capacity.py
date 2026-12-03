"""No LP. Replay every seven-dimensional plane orbit, the per-parity bounds and four-bad integer exhaustion."""
from itertools import combinations,combinations_with_replacement
from pathlib import Path
from collections import defaultdict,Counter
from math import comb,gcd
from functools import reduce
import sys
src=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().with_name('seven_augmented_orbits.tsv')
good=defaultdict(set);bad=defaultdict(set);caps={}; area=defaultdict(set);orbn=0;marked=0
for row in src.read_text().splitlines()[1:]:
 den,ns,nlab,_=row.split('\t');a=tuple(map(int,ns.split()));d=int(den);orbn+=1;marked+=int(nlab)
 assert tuple(sorted(a))==a and sum(a)==2*d and reduce(gcd,a,d)==1
 if a==(0,)*6+(1,)*2 and d==1:continue
 h=tuple(sum(sum(a[i] for i in ix)==d for ix in combinations(range(8),k))//(2 if k==4 else 1) for k in range(1,5)); w=sum(x*y for x,y in zip(h,(17,4,2,1)));s=sum(x%2 for x in a)
 (good if d%2 else bad)[w].add((d,a,h));area[s].add(sum(h));caps[d%2]=max(caps.get(d%2,0),w)
assert orbn==5235 and marked==66549475,(orbn,marked)
assert caps=={0:90,1:153},caps
assert {s:sorted(x for x in A if x>32)for s,A in area.items()}=={4:[48],6:[40],8:[35]}
assert len({(d,a,h)for w,V in good.items()if w>=149 for d,a,h in V})==1
pr=sorted({h for w,V in bad.items()for d,a,h in V if w>=86})
assert len(pr)==10,pr
remainder=(8,16,56,44); A=0
for v in combinations_with_replacement(pr,4):
 total=tuple(map(sum,zip(*v))); assert any(x<y for x,y in zip(total,remainder)),(v,total); A+=1
assert A==715 and 12*153-5*63<1580
print('PASS',orbn,'plane orbits',marked,'labeled; capacities odd/even',caps[1],caps[0],'; four-bad residual targets',remainder,',',A,'/ 715 eliminated')
print('four-bad allowed profiles',pr)
