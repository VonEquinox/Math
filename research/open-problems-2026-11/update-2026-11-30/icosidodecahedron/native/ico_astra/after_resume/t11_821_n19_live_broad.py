"""Independent wider coverage gate: no Gamma signed cones, no small-axis
support rank, and no K6 cut after deriving the forced three-edge triangle.
Dedup by exact set of uncovered 84 physical positive cells."""
from pathlib import Path
from functools import lru_cache
from collections import Counter
import json,subprocess,tempfile
P=Path(__file__).resolve().parent
D=json.loads((P/'t11_821_n19_metadata.json').read_text());V=D['RT'];L=D['L'];U=D['H'];FF={int(d):t for d,t in D['F'].items()}
def ors(x):
 a=0
 for i in x:a|=i
 return a
UU=[tuple(ors(t for t,z,m in I if t&h==t)for h in U)for I in V]
CC=[ors(m for t,z,m in I)for I in V];MM=[ors(z for t,z,m in I)for I in V]
@lru_cache(None)
def tri(f):return tuple((k,q)for d,(x,y,k,q) in FF.items() if not d&f)
@lru_cache(None)
def made(f,ids):
 return all( (ors(UU[i][j]for i in ids)&L[j])==L[j] for j in range(30)if f>>j&1)
M=(1<<84)-1
k0=Counter();L0=set();P0=set()
for row in (P/'t11_pair_grid24_sat8_all_candidates.dat').open():
 f,*a=map(int,row.split());ids=tuple(sorted(a))
 if (f,ids) in P0:continue
 P0.add((f,ids))
 if any(not V[i]for i in ids)or not made(f,ids):continue
 k0['true theta shape sets']+=1
 m=ors(MM[i]for i in ids);u=ors(CC[i]for i in ids)
 for k,q in tri(f):
  if (m|q).bit_count()>=8:
   k0['q16 marker upper & disjoint']+=1
   L0.add(M&~(u|k))
Q=json.loads((P/'q16_theta_ray_lift.json').read_text())
M0=sum(1<<D['E'].index([k[0],j])for i,j,k in Q['marks'])
print('strictly broader no Gamma/side rank/cut cover',dict(k0),'different exact unmet masks',len(L0),flush=True)
def w(x):return (x&((1<<64)-1),x>>64)
I=[*w(M0),len(D['C']),*(e for x in D['C']for e in w(x)),len(L0),8]
for i,v in enumerate(sorted(L0)):I.extend((i,*w(v)))
with tempfile.TemporaryDirectory(prefix='ico_821_broad_')as d:
 ex=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_q16_anchors19.cpp','-o',ex],check=True)
 with (P/'t11_821_n19_live_broad_survivors.dat').open('w')as f:
  subprocess.run([ex],input=' '.join(map(str,I))+'\n',text=True,stdout=f,check=True)
