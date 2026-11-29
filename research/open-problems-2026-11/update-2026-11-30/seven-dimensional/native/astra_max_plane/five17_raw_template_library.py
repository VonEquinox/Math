"""Build the complete 46080 raw 5D seventeens, of which the 75+cuts+exception ids occupy a 91-element catalogue. Uses the archived representative 1024, times the full label group, deduplicates before use."""
from itertools import permutations,combinations
from pathlib import Path
from functools import cache
from five7_cut_frontier import gen
import json,gzip,numpy as np
P=Path(__file__).parent
@cache
def get0():
 with gzip.open(P/'certificate_examples/five17_sixcut_templates.json.gz','rt')as f:ts=json.load(f)
 _,_,H=gen();E=list(combinations(range(6),2));C=[(1,*[int(i in e)for i in range(6)])for e in E];A=sorted({(1,*v)for v in permutations((-1,0,0,1,1,1))});DD=sorted({(2,*v)for v in permutations((0,0,1,1,1,1))});L=C+[(3,1,1,1,1,1,1)]+A+DD;D={h:i for i,h in enumerate(L)};base=np.array([sorted([D[H[i]]for i in aa]+[15]+[j for j,x in enumerate(cc)if x])for aa,cc in ts],dtype=np.uint8);xx=set()
 for p in permutations(range(6)):
  tab=np.array([D[(d,*[a[j]for j in p])]for d,*a in L],dtype=np.uint8);z=np.sort(tab[base],axis=1);xx.update(y.tobytes()for y in z)
 y=np.frombuffer(b''.join(sorted(xx)),dtype=np.uint8).reshape(-1,17);assert y.shape==(46080,17);return L,y
if __name__=='__main__':
 x,y=get0();print('native all templates',len(x),y.shape)
