from pathlib import Path
from sympy import Matrix,ilcm
p=Path(__file__).resolve().parent;exec((p/'saturated_capacity.py').read_text().split('c=Counter()')[0])
R=[]
for d,c,e in S:
 I=[sum(sum(c[i]for i in range(7)if x>>i&1)==d for x in o)for o in V];hq=int(c[0]+c[1]==d);R.append(I+[hq,1,int(e)])
for v in Matrix(R).nullspace():
 v=v*ilcm(*(r.q for r in v));a=list(v);print('relation',a,'on target',sum(a[i]*len(V[i])for i in range(7))+8*a[-1],a[7],a[-2]-3*a[-1])
print('R',R)
