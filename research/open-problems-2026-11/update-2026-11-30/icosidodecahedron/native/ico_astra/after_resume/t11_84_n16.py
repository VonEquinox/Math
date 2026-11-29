from q16_theta_ray_lift import actual
from real_rays import *
from original_eleven_cone_game import A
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
C=json.loads((P/'q16_raw_theta_circuits.json').read_text())
U=[]
for line in (P/'q16_nearopt_support17.dat').read_text().splitlines()[1:]:
 t=list(map(int,line.split()))
 if t[0]==0:U.append(t[1:])
print('literal 16 marked exact support portfolios',len(U),flush=True)
with tempfile.TemporaryDirectory(prefix='ico1166_')as d:
 f=Path(d)/'go'
 subprocess.run(['g++','-O3','-march=native',P/'t11_84_n16.cpp','-o',f],check=True)
 a=[*basis,*M,len(C),*(i for c in C for i in c),len(U),*(i for v in U for i in v)]
 with (P/'t11_84_n16_candidates.dat').open('w')as out:
  subprocess.run([f],input=' '.join(map(str,a))+'\n',text=True,stdout=out,check=True)
