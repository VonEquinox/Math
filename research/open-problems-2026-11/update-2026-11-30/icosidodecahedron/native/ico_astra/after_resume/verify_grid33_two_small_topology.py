from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
from fractions import Fraction as F
from math import lcm
import json,subprocess,tempfile,sys
S=list(zip(*data0()[0]));p=ref(S)[0];V=[tuple(q[i]for i in p)for q in S]
T0={tuple(q):w for q,b,w in json.loads((P/'t11_grid33_all_projective_direct.json').read_text())};assert len(T0)==270
T=set(T0);O0=[]
while T:
 J=min(T);R={tuple(sorted(cp[i]for i in J))for cp,_ in Gp};assert R<=T;T-=R; O0.append((J,T0[J],len(R)))
assert sorted(n for j,w,n in O0)==[30,120,120]

def amin(a):
 r=a[0]
 for x in a[1:]:
  if sign(sub(x,r))<0:r=x
 return r

from itertools import combinations,product
from collections import Counter
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];Ed={tuple(x):j for j,x in enumerate(K)}
R2={sum(1<<Ed[e]for e in (x,x[::-1]))for x in combinations(range(6),2)}
R3={sum(1<<j for j in f)for x,y,z in combinations(range(6),3)for f in product((Ed[x,y],Ed[y,x]),(Ed[x,z],Ed[z,x]),(Ed[y,z],Ed[z,y]))}
def lin(T):
 L=[];I=[]
 for y in T:
  a=list(map(F,y))
  for b,i in zip(L,I):
   z=a[i]
   if z:a=[x-z*y for x,y in zip(a,b)]
  p=next((i for i,c in enumerate(a)if c),None)
  if p is not None:L.append([x/a[p]for x in a]);I.append(p)
 return len(L)
def okay(R,c,d):
 T=[[*(r[i]for i in R),*q]for r,q in zip(A,c)];Z=[t for j,t in enumerate(T)if not(d>>j&1)];rr=lin(Z);r0=lin([t[:-2]for t in Z]);
 if rr!=r0:return False
 return all(lin(Z+[t])>rr for j,t in enumerate(T)if d>>j&1)
C=Counter();L0=[]
for J,G,np in O0:
 I=sum(G,[]);M=[]
 for i in range(1,3):
  for j in range(1,3):
   D=[0]*9;D[0]=D[3*i+j]=1;D[j]=D[3*i]=-1
   for k in range(4):M.append([mul((a,0),V[h][k])for a,h in zip(D,I)])
 f=ker(M);assert len(f)==1;coef=[div(t,f[0][0])for t in f[0]];assert all(sign(z)>0 for z in coef)
 Z=[[tuple(mul(x,coef[3*i+j])for x in S[G[i][j]])for j in range(3)]for i in range(3)]
 Y=[tuple(amin([Z[i][j][r]for i in range(3)])for r in range(32))for j in range(3)]
 U=[tuple(sub(a,b)for a,b in zip(Z[i][0],Y[0]))for i in range(3)]
 assert all(tuple(sumq((x,y))for x,y in zip(U[i],Y[j]))==Z[i][j]for i in range(3)for j in range(3))
 r=[i for i in range(32)if all(sign(y[i])>0 for y in Y)]
 delta=tuple(sumq(mul((a,0),x)for a,x in zip(t,U[0])if a and x!=O)for t in A)
 j0=sum(1<<j for j in J)
 for q in sorted(R2|R3):
  if q&j0:continue
  key=(np,q.bit_count())
  C[key,'test']+=1
  if okay(r,delta,q):
   print('affine feasible at mandatory native reverse-pair or triangle',np,J,[i for i in range(30)if q>>i&1],flush=True)
   C[key,'affine']+=1;L0.append((J,q))
print('all exact gauge topology tests',dict(C),flush=True)
(P/'grid33_two_small_topology_survivors.json').write_text(json.dumps(L0,separators=(',',':'))+'\n')
