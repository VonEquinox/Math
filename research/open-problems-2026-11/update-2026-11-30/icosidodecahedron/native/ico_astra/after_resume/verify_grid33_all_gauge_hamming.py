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

with tempfile.TemporaryDirectory(prefix='ico_all_gauge_hamming_')as d:
 ex=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'verify_grid33_all_gauge_hamming.cpp','-o',ex],check=True)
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
  n=lcm(*(v.denominator for u in delta for v in u));I=[len(r),*(j for a,c in zip(A,delta)for j in [*(a[i]for i in r),*(int(v*n)for v in c)])]
  print('actual 3x3 native grid orbit',np,J,'common gauge raw coords',r,flush=True)
  subprocess.run([ex,*sys.argv[1:]],input=' '.join(map(str,I))+'\n',text=True,check=True)
print('Exact affine-gauge support scan done for all three physical H3 orbits; any survivors are upper candidates, not automatically positive',flush=True)
