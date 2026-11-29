"""Replay every sharp point of the nonunit-count/plane-count curve without random search."""
import json,sys
from pathlib import Path
from all_realisable_four import C
p=Path(__file__).parent
def weight(r):return 3*(r&31).bit_count()+(r>>5).bit_count()
assert len(C)==421 and max(2*(r&31).bit_count()+(r>>5).bit_count() for r in C if weight(r)<12)==6
ex={int(k):v for k,v in json.loads((p/'four-k7-whole-frontier-witnesses.json').read_text()).items()};ex.update({int(k):v for k,v in json.loads((p/'four-k7-extra-frontier-witnesses.json').read_text()).items()});ex[16]=json.loads((p/'four16-four-raw.json').read_text());
ff=(p/'local4-raw-7-15.dat').open();next(ff);ex[15]=list(map(int,next(ff).split()));ff.close();lower={}
for m in range(15,25):
 r=ex[m];assert len(r)==m and all(h in C and h for h in r);hits=[sum(h>>i&1 for h in r) for i in range(15)];B=sum(weight(h)<12 for h in r);assert min(hits)>=7;assert B==(0 if m==15 else 4 if m==16 else min(m,(5*m-70)//2));lower[m]=B
print('PASS sharp whole 4D k7 frontier:',lower,'; all m>=24 by adding only nonunit planes')
