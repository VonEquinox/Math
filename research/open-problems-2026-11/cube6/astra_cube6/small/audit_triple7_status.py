"""Research status; no counts with an incomplete search are called closures."""
from pathlib import Path
import sys
from collections import Counter
P=Path(__file__).parent
def keys(fn):return {tuple(map(int,l.split()[:2])) for l in (P/fn).open()}
S=keys('triple7-semi.in');O=keys('triple7-m.in');assert S<=O;H={}
files=['triple7-exact.log','triple7-semi-exact.log','triple7-combined.log','triple7-sat.log']
files.extend(str(f.relative_to(P)) for f in (P/'triple7-shards').glob('*.log'));closed=set()
for nm in files:
 fn=P/nm
 if not fn.exists():continue
 for ln in fn.open():
  a=ln.split()
  if not ('opt'in a):continue
  k=int(a[0]),int(a[2])
  if 'closed' in a:
   assert a[a.index('yes')+1]=='0';valid=a[a.index('closed')+1]=='1'
  elif 'result'in a:
   ret=int(a[a.index('result')+1]);assert ret!=10;valid=ret==20
  else:continue
  if k in S and valid:closed.add(k)
   # gid, option are globally fixed by six7.graphs / sig6-7.json.
# An optional full automorphism-orbit disjunction on remaining star+edge cases.
pre=P/'triple7-split.in';mom=P/'triple7-split-m.in'
if pre.exists() and mom.exists():
 re=keys(pre.name);ms=keys(mom.name);assert ms<=re
 full_parent=keys('triple7-hard8core.in');rr={}
 for f in (P/'triple7-split-shards').glob('*.log'):
  for line in f.open():
   a=line.split()
   if 'opt' not in a:continue
   z=(int(a[0]),int(a[2]));assert z in ms and z not in rr and a[a.index('yes')+1]=='0';rr[z]=a[a.index('closed')+1]=='1'
 finished=0
 for g,o in full_parent:
  raw={x for x in re if x[0]==g and x[1]//10000==o};need={x for x in ms if x[0]==g and x[1]//10000==o}
  assert raw and {x[1]-o*10000 for x in raw}==set(range(len(raw)))
  if all(rr.get(x,False) for x in need):
   closed.add((g,o));finished+=1
 print('stabilizer check',len(re),'disjoint suborbits;',len(ms),'moment survivors;',sum(rr.values()),'complete;',finished,'of',len(full_parent),'parents closed this way')
print('complete triple root/aggregate families after checks: 1710 ->',len(keys('triple7.in')),'->',len(O),'->',len(keys('triple7-directed.in')),'->',len(S))
print('exact negative original-form or further valid projected cases:',len(closed),'of',len(S),'still',len(S-closed),sorted(S-closed)[:10])
if '--require-complete' in sys.argv:assert S==closed
