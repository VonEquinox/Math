"""Derive, rather than assume, that the two forced right factors in a five-node K6 support are the positive and negative parts of a physical five-fold axis height, up to scaling."""
from pathlib import Path
from fractions import Fraction
from itertools import combinations
from residual_screen import sign,mul,add,sub,div,matrix_rank
import json
p=Path(__file__).resolve().parent;d=p/'nativeGraph';z=json.load((d/'forced233699955_1.json').open());S=[[tuple(t)for t in r]for r in z['S']];s=[r for r in S if sum(t!=(0,0)for t in r)==10];assert len(s)==2;J=z['columns'];v=[tuple(tuple(y)for y in x)for x in json.load((p.parent/'ico_mining/ico_exact.json').open())['vertices']];V=[v[j]for j in J];F=[sub(a,b)for a,b in zip(*s)];r=[];f=[]
for i in range(30):
 if matrix_rank([V[q]for q in r]+[V[i]])>len(r):r.append(i)
 if len(r)==3:break
C=[list(V[i])+[F[i]]for i in r]
for j in range(3):
 k=next(k for k in range(j,3)if C[k][j]!=(0,0));C[k],C[j]=C[j],C[k];c=C[j][j];C[j]=[div(v,c)for v in C[j]]
 for i in range(3):
  if i!=j:
   c=C[i][j];C[i]=[sub(a,mul(c,b))for a,b in zip(C[i],C[j])]
n=[r[-1]for r in C]
for p0,t,u,f in zip(V,*s,F):
 x=(0,0)
 for a,b in zip(n,p0):x=add(x,mul(a,b))
 assert x==f and (t==x if sign(x)>0 else t==(0,0))and(u==sub((0,0),x)if sign(x)<0 else u==(0,0))
L={}
for y in F:L[y]=L.get(y,0)+1
assert sorted(L.values())==[5,5,5,5,10];print('PASS forced hinge physical direction Q(phi) coordinates',[[str(a),str(b)]for a,b in n],'five horizontal levels',[(t,j)for t,j in sorted(L.items())],flush=True)
facets=[set(v)for v in json.load((p.parent/'ico_mining/ico_exact.json').open())['facets']];ext=[{J[j]for j,x in enumerate(F)if x==t}for t in((0,4),(0,-4))];assert all(len(s)==5 and s in facets for s in ext);print('PASS the highest and lowest level sets are precisely opposite actual pentagon facets',sorted(ext[0]),sorted(ext[1]),flush=True)
