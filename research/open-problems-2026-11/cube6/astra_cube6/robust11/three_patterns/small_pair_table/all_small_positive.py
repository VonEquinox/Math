"""Standalone integer verification of the strict witnesses, including generators for small weights/stacking, checked in every one of the seven affine charts."""
from pathlib import Path
import sys,json
from collections import Counter
D=Path(__file__).resolve().parent;P=D.parent;W=P/'positive_real_spectrum'
m=[0,5,7,9,11,13,15,18,20,23,25,28,30,32,35,37,40,42,44,47,49,51,54,56,59,61,64]
C={v['k']:[(1,a)for a,x in v['hyperplanes']for _ in range(x)]for v in json.loads((P/'strict_spectrum_release/certificates.json').read_text())['blocks']}
C[1]=[(1,[1,1,0,0,0,0,0])]+[(1,[int(i==j or i==6)for i in range(7)])for j in range(2,6)]
for k in range(1,27):
 f=W/f'strict-k{k}-m{m[k]}.json'
 if f.exists():C[k]=json.loads(f.read_text())['planes']
 if k==11:C[11]=C[5]+C[6]
 assert len(C[k])==m[k] and all(d>0 and sum(c)==2*d and len(c)==7 for d,c in C[k])
 G=[[sum(sum(c[j]*(-1 if s>>j&1 else 1)for j in range(7))==0 for d,c in C[k]) for s in range(128)if not(s>>i&1)]for i in range(7)]
 for i in range(7):
  U=[s for s in range(128)if not(s>>i&1)];assert G[i][U.index(0)]==G[i][U.index(3 if not(3>>i&1)else 124)]==0
  assert min(g for s,g in zip(U,G[i])if s not in (0,3,124))>=k and all(g==G[6][min(s,127^s)]for g,s in zip(G[i],U))
 print('strict witness',k,len(C[k]),dict(sorted(Counter(G[6][j]for j in range(1,64)if j!=3).items())))
print('PASS: all 26 strict upper witnesses in every chart; includes the grade-13 sharp lower witness.')
