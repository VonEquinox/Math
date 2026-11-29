from pathlib import Path
from collections import Counter
from itertools import combinations
import subprocess,tempfile,json
P=Path(__file__).resolve().parent;d=json.loads((P/'q16_theta_ray_lift.json').read_text())
H=[a[-1]for a in d['L']];L=[a[-2]for a in d['L']]
E=[(i,j)for i in range(16)for j,m in enumerate(L)if m>>i&1]
M=[(a[0],j)for i,j,a in d['marks']]
assert len(E)==84 and len(M)==16 and len({i for i,j in M})==16
V=[]
for m in range(1,1<<16):
 f=sum(1<<j for j,s in enumerate(H)if s&m==m)
 if not f:continue
 k=[a for a,(i,j)in enumerate(M)if (m>>i&1)and(f>>j&1)]
 assert len(k)<=1
 U=[a for a,(i,j)in enumerate(E)if m>>i&1 and f>>j&1]
 V.append([m,k[0]if k else-1,len(U),*U])
print('true rank-six 16 primitive rows fixed all required entries',len(E),'usable type choices',len(V),flush=True)
with tempfile.TemporaryDirectory(prefix='icoNear17_')as t:
 exe=Path(t)/'go';subprocess.run(['g++','-O3','-march=native',P/'q16_nearopt_cover.cpp','-o',exe],check=True)
 rr=subprocess.run([exe],input=' '.join(map(str,[len(V),len(E),*(z for x in V for z in x)]))+'\n',capture_output=True,text=True,check=True).stdout.splitlines()
 print(rr[0],flush=True)
 (P/'q16_nearopt_support17.dat').write_text('\n'.join(rr)+'\n')
