"""Exact necessary pointwise raw active tests for proper noncoplanar 8-ray grid; no factors inferred."""
from real_rays import *
from original_eleven_cone_game import A
import subprocess,tempfile,json
S=list(zip(*data0()[0]));SR=[sum(1<<i for i,z in enumerate(v)if z!=O)for v in S]
Rj=[[sum(1<<i for i,x in enumerate(z)if x>0),sum(1<<i for i,x in enumerate(z)if x<0)]for z in A]
C=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text())
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];N=[sum(1<<k for k in e)for e in K]
F=[*C['3'],*C['4']];D=[list(map(int,l.split()))for l in (P/'t11_grid_8_native_geometry_candidates.dat').read_text().splitlines()];D=[t for t in D if t[1]==6]
def rows(L):
 for v in L:
  M=(1<<32)-1
  while v:
   b=v&-v;v^=b;M&=SR[b.bit_length()-1]
  yield M
with tempfile.TemporaryDirectory(prefix='ico_grid_8_axis_')as d:
 ex=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_grid_8_pure_common_axis.cpp','-o',ex],check=True)
 with (P/'t11_grid_8_pure_common_axis_candidates.dat').open('w')as f:subprocess.run([ex],input=' '.join(map(str,[*(x for r in Rj for x in r),*N,len(F),*F,len(D),*(x for j,k,*r in D for x in (j,*rows(j^z for z in r)))]))+'\n',stdout=f,text=True,check=True)
