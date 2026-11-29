from itertools import permutations
from pathlib import Path
import sys
p=Path(__file__).resolve().parent;k=int(sys.argv[1]);P={tuple(map(int,s.split()))for s in(p/f'marks{k}.lst').read_text().splitlines()};G=[a+b for a in permutations(range(2))for b in permutations(range(2,7))];R=[];U=set()
for v in sorted(P):
 if v in U:continue
 def act(g):
  a=[sum(1<<g[j]for j in range(6)if s>>j&1)for s in v];return tuple(sorted(min(z,127^z)for z in a))
 O={act(g)for g in G};assert not(O-P or O&U);U|=O;R.append((v,len(O)))
assert P==U
print('signed quotient allowed strict patterns',k,'labelled',len(P),'orbits',len(R))
for v,m in R:print(m,*v)
(p/f'orbits{k}.lst').write_text(''.join(' '.join(map(str,list(v)))+'\n'for v,m in R))
