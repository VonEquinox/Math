"""Common affine rowspace test for K5 residual; compulsory numerical row heights for rank4, never assume rank preservation under a nonnegative factorization."""
from pathlib import Path
import json
from residual_screen import *
from collections import Counter
p=Path(__file__).resolve().parent;t=p/'nativeGraph';X=json.load((t/'forced233699955_1.json').open());S=[[tuple(v)for v in r]for r in X['S']];P=[{j for j,v in enumerate(s)if v!=O}for s in S];H=[i for i,u in enumerate(P)if len(u)==10];C=[i for i,u in enumerate(P)if all(not P[h]<=u for h in H)];I=[]
for i in C:
 if matrix_rank([S[j]for j in I+[i]])>len(I):I.append(i)
assert len(I)==4 and matrix_rank([S[j]for j in C])==4 and all(matrix_rank([S[j]for j in I+[h]])==5 for h in H)
def coord(B,w):
 a=[list(q)for q in zip(*B,w)];n=len(B);z=0
 for j in range(n):
  k=next(k for k in range(z,len(a))if a[k][j]!=O);a[z],a[k]=a[k],a[z];v=a[z][j];a[z]=[div(t,v)for t in a[z]]
  for k in range(len(a)):
   if k!=z and a[k][j]!=O:
    u=a[k][j];a[k]=[sub(t,mul(u,v))for t,v in zip(a[k],a[z])]
  z+=1
 assert all(all(x==O for x in row)for row in a[z:]);res=[x[-1]for x in a[:z]];assert all(dot(res,r)==y for r,y in zip(zip(*B),w));return res
res=[]
for i,u in enumerate(P):
 if i in H+C:continue
 h,=[h for h in H if P[h]<=u];b=coord([S[j]for j in I+[h]],S[i])[-1];cand=[div(S[i][j],S[h][j])for j in P[h]];cap=next(z for z in cand if all(sign(sub(z,r))<=0 for r in cand));res.append((i,h,b,cap));print('row',i,'dependent on hinge',h,'affine-normalizing amplitude',tuple(map(str,b)),'cap',tuple(map(str,cap)),'relative',sign(b),sign(sub(b,cap)),flush=True)
print('rank4 needed motif',dict(Counter((sign(b),sign(sub(b,cap)))for _,_,b,cap in res)),flush=True)
if all(sign(b)>=0 and sign(sub(b,c))<=0 for _,_,b,c in res):
 Y=[S[i]for i in C]+[[sub(u,mul(b,v))for u,v in zip(S[i],S[h])]for i,h,b,c in res];assert matrix_rank(Y)==4;print('ALL allowed, one unique projectively fixed rank4 residual; source row min(support) histogram',dict(Counter(sum(v!=O for v in r)for r in Y)),flush=True)
