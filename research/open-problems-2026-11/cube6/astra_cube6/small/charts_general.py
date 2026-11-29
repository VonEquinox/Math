"""Pointed five-cube envelopes (modulo the S5 preserving its merged label)."""
from itertools import permutations,combinations
from pathlib import Path
from functools import lru_cache
import sys,json
p=Path(__file__).resolve().parent;k,M=map(int,sys.argv[1:3]);r=list(range(6));S6=list(permutations(r))
def Vp(g):
 arr=[]
 for v in range(1,32):
  w=sum(1<<g[i] for i in r if v>>i&1)
  if w&32:w^=63
  arr.append(w-1)
 return arr
maps=[Vp(g) for g in S6]
@lru_cache(None)
def images(m):
 return tuple(sum(1<<w for i,w in enumerate(mg) if m>>i&1) for mg in maps)
cuts={(i,j):sum(1<<(v-1) for v in range(1,32) if (v>>i^v>>j)&1) for i,j in combinations(r,2)}
unpointed={}
for fn in sorted((p/f'five_{k}_{M}').glob('g*.json')):
 d=json.loads(fn.read_text());g=[cuts[tuple(e)] for e in d['cuts']]
 for a in d['solutions']:
  h=tuple(sorted(g+a))
  if h not in unpointed:unpointed[h]=1
if len(sys.argv)>3:
 for arg in sys.argv[3:]:
  for ln in open(arg):
   h=tuple(sorted(map(int,ln.split()[1:])))
   unpointed[h]=1
def allcharts(h):
 tok=list(zip(*(images(m) for m in h)));o=set()
 for z in range(6):
  pointed=min(tuple(sorted(x)) for g,x in zip(S6,tok) if g[z]==5)
  o.add(pointed)
 return o
cs=set();ubs=set()
for hh in unpointed:
 if hh in ubs:continue
 ss=allcharts(hh);cs|=ss
 ubs.update(tuple(sorted(z)) for z in zip(*(images(m) for m in hh)))
print('nraw',len(unpointed),'nS6marked',len(cs),'nlabelled',len(ubs))
out=p/f'charts-{k}-{M}.txt';out.write_text(''.join(' '.join(map(str,x))+'\n' for x in sorted(cs)))
