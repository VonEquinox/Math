from itertools import permutations
from functools import reduce
from operator import xor
from pathlib import Path
D=(0,1,2);lab=[v for v in range(16)if v not in D];idx={v:i for i,v in enumerate(lab)}
def xs(bs):
 u=[0]
 for b in bs:u +=[v^b for v in u]
 return u
def basis(seq):
 L=[];I=[];Y={0}
 for j,v in enumerate(seq):
  if v not in Y:L.append(v);I.append(j);Y|={u^v for u in Y}
 return L,I
C=[v for v in range(1<<13)if v.bit_count()%2==0 and reduce(xor,[a for i,a in enumerate(lab)if v>>i&1],0)==0];B,_=basis(C);assert len(B)==8;cw=xs(B);lam=[sum(((b>>i)&1)<<j for j,b in enumerate(B))for i in range(13)];T=[[y for y,w in enumerate(cw)if w.bit_count()==4 and w>>i&1]for i in range(13)]
Lb,ix=basis(lam);src=xs(Lb);aut=[]
for bs in permutations(range(1,16),4):
 P=xs(bs)
 if len(set(P))<16:continue
 for a in D:
  if {P[i]^a for i in D}!=set(D):continue
  pm=[idx[P[v]^a]for v in lab];dst=xs([lam[pm[i]]for i in ix]);U=[0]*256
  for i,j in zip(src,dst):U[i]=j
  assert all(U[l]==lam[pm[i]]for i,l in enumerate(lam));aut.append(U)
out=Path(__file__).parent/'n8_odd_model.txt'
with out.open('w')as f:
 print(*lam,file=f)
 for h in T:print(len(h),*h,file=f)
 print(len(aut),file=f)
 for p in aut:print(*p,file=f)
print('autom',len(aut),'mandatory lengths',list(map(len,T)), 'code word4',sum(w.bit_count()==4 for w in cw))
