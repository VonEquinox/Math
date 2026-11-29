from pathlib import Path
from residual_screen import *
import json
p=Path(__file__).resolve().parent;t=p/'nativeGraph';X=json.load((t/'K5rank4_poly.json').open());S=[[tuple(x)for x in w]for w in X['matrix']];B=[]
for v in S:
 if not B or matrix_rank(B+[v])>len(B):B.append(v)
P=list(zip(*B));assert len(B)==4
for G in json.load((t/'K5rank4GridCandidates.json').open()):
 eq=[]
 for i in range(1,4):
  for j in range(1,5):
   for k in range(4):
    a=[O]*20
    for u,v,sg in((0,0,1),(i,j,1),(0,j,-1),(i,0,-1)):q=G[u][v];a[q]=mul((sg,0),P[q][k])
    eq.append(a)
 piv=[];A=[v.copy()for v in eq];h=0
 for i in range(20):
  j=next((j for j in range(h,len(A))if A[j][i]!=O),None)
  if j is None:continue
  A[h],A[j]=A[j],A[h];v=A[h][i];A[h]=[div(x,v)for x in A[h]]
  for j in range(len(A)):
   if j!=h and A[j][i]!=O:
    v=A[j][i];A[j]=[sub(x,mul(v,y))for x,y in zip(A[j],A[h])]
  piv.append(i);h+=1
 free=[j for j in range(20)if j not in piv];nn=[]
 for j in free:
  v=[O]*20;v[j]=U
  for i,k in enumerate(piv):v[k]=neg(A[i][j])
  assert all(dot(x,v)==O for x in eq);nn.append(v)
 print('actual grid row labels',G,'linear projective dimensions',20-h,'null signs',[[[sign(z[q])for q in r]for r in G]for z in nn],flush=True)
 if len(nn)==1:
  z=nn[0];s={sign(x)for x in z};print('strict one-sign scale possible?',len(s)==1 and 0 not in s,'sign counts', {i:sum(sign(q)==i for q in z)for i in s},flush=True)
