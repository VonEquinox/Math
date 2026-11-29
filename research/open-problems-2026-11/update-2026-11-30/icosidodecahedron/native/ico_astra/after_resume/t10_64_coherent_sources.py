"""Exact raw simultaneous source-sharing test after the independent
all-minimal-circuit two-by-two filter. No rank is inferred from an
unbounded numerical solve."""
from q16_theta_ray_lift import actual
from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
import json,subprocess,tempfile
R0=actual()[0]
r=[sum(1<<i for i,v in enumerate(r)if v!=O)for r in R0]
u=json.loads((P/'q16_theta_ray_lift.json').read_text());basis=[]
for m,v in u['R']:
 x=0
 for i,y in enumerate(r):
  if m>>i&1:x|=y
 basis.append(x)
M=[sum(1<<j for j,a in enumerate(A)if a[i])for i in range(32)]
CC=json.loads((P/'q16_raw_theta_circuits.json').read_text())
L=[list(map(int,l.split()))for l in (P/'q16_nearopt_support17.dat').read_text().splitlines()[1:]]
q=[list(map(int,l.split()[1:]))for l in (P/'t10_64_three_grids_exact2_candidates.dat').read_text().splitlines()]
EE=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
PQ=[(sum(1<<i for i,v in enumerate(r)if v>0),sum(1<<i for i,v in enumerate(r)if v<0),*e)for r,e in zip(A,EE)]
DS=sorted({sum(1<<g[j]for j in range(30)if d>>j&1)for d,*_ in json.loads((P/'t10_r2_small_cycles.json').read_text())for g,r in Gp})
assert len(DS)==219
U=[*basis,*M,*(q for r in PQ for q in r),len(CC),*(q for r in CC for q in r),len(DS),*DS,len(q)]
for i,a,b,c,k,z in q:U.extend([i,a,b,c,*L[i]])
with tempfile.TemporaryDirectory(prefix='ico_coherent_')as t:
 exe=Path(t)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_64_coherent_sources.cpp','-o',exe],check=True)
 u=subprocess.run([exe],input=' '.join(map(str,U))+'\n',capture_output=True,text=True,check=True).stdout.splitlines()
 print(u[-1],flush=True)
 (P/'t10_64_coherent_sources_candidates.dat').write_text('\n'.join(u[:-1])+'\n')
