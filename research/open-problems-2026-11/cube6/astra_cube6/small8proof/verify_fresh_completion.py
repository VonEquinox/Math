"""Independently audit stage/leaf coverage of a *fresh* run (not a substitute for
valid mathematical certification at individual nodes). Requires all positive
controls and explicit all-fixed integer checking in the participating solver."""
from pathlib import Path
import sys,collections,hashlib
W=Path(sys.argv[1]);Q=W/(sys.argv[2] if len(sys.argv)>2 else 'parfix')
def keys(f):
 a=[tuple(map(int,l.split()[:2])) for l in f.open()];assert len(a)==len(set(a));return set(a)
def cases(f):
 d={}
 for l in f.open():
  w=l.split()
  if 'opt' not in w:continue
  k=(int(w[0]),int(w[2]));assert k not in d and w[w.index('yes')+1]=='0';d[k]=w[w.index('closed')+1]=='1'
 return d
cs=[x.split() for x in (W/'coarse.log').open() if ' cert ' in x];assert len(cs)==681 and sum(x[4]=='1' for x in cs)==566
base=keys(W/'t2b1.in');assert len(base)==1590
assert keys(W/'suborbits.in')=={(52,120000+i) for i in range(77)}|{(52,290000+i) for i in range(4)}
split=cases(W/'fixed-split.log');assert set(split)==keys(W/'suborbits-m.in') and len(split)==55 and all(split.values())
pc=[x for x in (W/'fixed-positives.log').open() if ' opt ' in x];assert len(pc)==3 and all('yes 1' in l for l in pc)
n=0;old=base-{(52,12),(52,29)};assert len(old)==1588
print('fresh graph roots 681, coarse closures 566, three independent positive controls; K2,5 disjunction 81 -> 55 and every leaf excluded')
while old:
 fn=Q/f'phase-{n}.in';assert fn.exists(),f'Pending: no phase {n} input; {len(old)} still open'
 assert keys(fn)==old
 seen={};jobs=sorted(Q.glob(f'phase-{n}-job-*.in'))
 for j in jobs:
  assert j.with_suffix('.log').exists(),f'Pending: {j.stem}'
  got=cases(j.with_suffix('.log'));assert set(got)==keys(j),f'Pending/incomplete: {j.stem}; got {len(got)} of {len(keys(j))}'
  assert not(set(got)&set(seen));seen.update(got)
 assert set(seen)==old
 old={x for x,b in seen.items() if not b};print('stage',n,'exact negative',len(seen)-len(old),'pending',len(old));n+=1
for f in (W/'sig_search_cut_fixed',):
 print(f.name,'sha256',hashlib.sha256(f.read_bytes()).hexdigest())
print('PASS fresh lower bound f(6,8)>20; together with 21-plane upper, f(6,8)=21')
