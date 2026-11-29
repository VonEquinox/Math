from pathlib import Path
from itertools import combinations_with_replacement as cw
import json,sys
p=Path(__file__).resolve().parent;S=p.parents[1]/'height_spectrum';C=[]
def comp(i,n,v):
 if i==6:C.append(tuple(1-z for z in v+(n,)));return
 for z in range(n+1):comp(i+1,n-z,v+(z,))
comp(0,5,());ix={c:i for i,c in enumerate(C)};types=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5]
def ty(c):return types.index(tuple(sorted((1-z for z in c if z!=1),reverse=True)))
for v in (0,3,5):
 R=[tuple(map(int,l.split()))for l in(S/f'h{v}.txt').read_text().splitlines()[1:]];assert all(r[0]==1 for r in R);cs=[r[1:]for r in R];sg=[sum(c[i]==1 for c in cs)for i in range(7)];si=next((i for i,a in enumerate(sg)if a>13),None);md=0 if si is None else 1 if si<2 else 2
 if si is not None:
  pp=(si,)+tuple(j for j in range(7)if j!=si);cs=[tuple(c[i]for i in pp)for c in cs]
 cc=list(map(ty,cs));nums=[cc.count(i)for i in range(7)];(p/f'raw-positive-h{v}.jobs').write_text(' '.join(map(str,(f'rh{v}',13,v,*nums,md)))+'\n');(p/f'raw-positive-h{v}.rows').write_text(' '.join(str(ix[c])for c in cs if ty(c)in(3,4,5))+'\n')
