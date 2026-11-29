from pathlib import Path
from itertools import combinations
import numpy as np
P=Path(__file__).resolve().parent;H=np.fromfile(P/'nonedge.bin','<u8');V=[x for x in range(1,128) if x.bit_count()<=3];E=list(combinations(range(7),2));mask=[sum(1<<i for i,v in enumerate(V) if not((v>>a^v>>b)&1)) for a,b in E];assert all(h.bit_count()==31 for h in mask)
PATS={}
for n in range(7):
 for y in combinations([i for i in range(7)if i!=n],3):
  A=[1 if j in y else -1 if j==n else 0 for j in range(7)];h=sum(1<<i for i,v in enumerate(V) if sum(A[j] for j in range(7) if v>>j&1)==1);PATS[h]=sum(1<<k for k,e in enumerate(E) if n in e and any(i in y for i in e))
assert len(PATS)==140;found={}
for j,hh in enumerate(H):
 h=int(hh);e=sum(1<<i for i,m in enumerate(mask) if (h&m).bit_count()==16)
 if e:found[h]=e
assert found==PATS;print('PASS: all 223538 real noncuts checked, exactly 140 that become a true cut, each on precisely its three -/+ label pairs.')
if __name__=='__main__':(P/'conditional-cut-impact.dat').write_text(''.join(f'{i} {PATS[int(m)]}\n'for i,m in enumerate(H) if int(m) in PATS))
