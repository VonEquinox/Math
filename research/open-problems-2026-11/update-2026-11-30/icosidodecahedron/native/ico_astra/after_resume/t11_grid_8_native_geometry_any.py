from real_rays import *
from itertools import combinations
import json,subprocess,tempfile
S=list(zip(*data0()[0]));p=ref(S)[0];V=[tuple(v[i]for i in p)for v in S];M=[]
for I in combinations(range(30),3):
 n=ker([V[i]for i in I])[0]
 a=[sign(sumq(mul(x,y)for x,y in zip(v,n)))for v in V]
 P0=sum(1<<i for i,z in enumerate(a)if z==1);N0=sum(1<<i for i,z in enumerate(a)if z==-1)
 M.append((*I,P0,N0,((1<<30)-1)^(P0|N0)))
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
with tempfile.TemporaryDirectory(prefix='ico_grid_8_hulls_')as d:
 ex=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_grid_8_native_geometry_any.cpp','-o',ex],check=True)
 with (P/'t11_grid_8_native_geometry_any_candidates.dat').open('w')as f:subprocess.run([ex],input=' '.join(map(str,[*(x for e in K for x in e),len(M),*(x for r in M for x in r)]))+'\n',stdout=f,text=True,check=True)
