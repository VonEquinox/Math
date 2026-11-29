from pathlib import Path
import json,subprocess,tempfile,sys,os
from itertools import combinations,product
P=Path(__file__).resolve().parent
H=Path(os.getenv('ICO_BASE',str(P.parent.parent/'verified_math_archive/research/open-problems-2026-11/ico/replay/ico_astra'))).resolve()
a=json.loads((P/'q16_theta_ray_lift.json').read_text())
L=[x[-2] for x in a['L']];U=[x[-1]for x in a['L']]
E=[(i,j)for j,q in enumerate(L)for i in range(16)if q>>i&1]
assert len(E)==84
M=sum(1<<E.index((t[0],j))for _,j,t in a['marks'])
C=[]
for m in range(1,65536):
 q=sum(1<<l for l,(i,j)in enumerate(E)if m&U[j]==m and m>>i&1)
 if q:C.append(q)
ed=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];R={tuple(x):i for i,x in enumerate(ed)}
Q={sum(1<<i for i in f)for a,b,c in combinations(range(6),3)for f in product((R[a,b],R[b,a]),(R[a,c],R[c,a]),(R[b,c],R[c,b]))}
def words(x):return [x&((1<<64)-1),x>>64]
# Fixed native anchor S_j may only supply its own physical j and it
# covers every true demanded row of that j exactly.
budget=int(sys.argv[1])if len(sys.argv)>1 else 16
Z=[*words(M),len(C),*(q for m in C for q in words(m)),len(Q),budget]
for m in sorted(Q):Z.extend((m,*words(sum(1<<l for l,(i,j)in enumerate(E)if not m>>j&1))))
with tempfile.TemporaryDirectory(prefix='ico_q16_triangle_')as t:
 f=Path(t)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_q16_anchors19.cpp','-o',f],check=True)
 with (P/f't11_q16_anchor_budget_{budget+3}_survivors.dat').open('w') as out:subprocess.run([f],input=' '.join(map(str,Z))+'\n',text=True,stdout=out,check=True)
