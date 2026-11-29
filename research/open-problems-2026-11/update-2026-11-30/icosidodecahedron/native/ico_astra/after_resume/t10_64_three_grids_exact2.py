"""Perform the simultaneous three-grid width compatibility check."""
from q16_theta_ray_lift import actual
from real_rays import *
from original_eleven_cone_game import A
from collections import Counter
import json,subprocess,tempfile
R0=actual()[0]
r=[sum(1<<i for i,v in enumerate(r)if v!=O)for r in R0]
u=json.loads((P/'q16_theta_ray_lift.json').read_text())
basis=[]
for m,v in u['R']:
 x=0
 for i,y in enumerate(r):
  if m>>i&1:x|=y
 basis.append(x)
M=[sum(1<<j for j,a in enumerate(A)if a[i])for i in range(32)]
B=[v[-1]for v in u['L']]
L=[list(map(int,l.split()))for l in (P/'q16_nearopt_support17.dat').read_text().splitlines()[1:]]
CC=json.loads((P/'q16_raw_theta_circuits.json').read_text())
with tempfile.TemporaryDirectory(prefix='ico_three_grid_')as t:
 exe=Path(t)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_64_three_grids_exact2.cpp','-o',exe],check=True)
 u=subprocess.run([exe],input=' '.join(map(str,[*basis,*M,*B,len(CC),*(y for v in CC for y in v),len(L),*(q for x in L for q in x)]))+'\n',capture_output=True,text=True,check=True).stdout.splitlines()
 print(u[-2],flush=True);print('lone support counts',u[-1],flush=True)
 (P/'t10_64_three_grids_exact2_candidates.dat').write_text('\n'.join(u[:-2])+'\n')
