"""Rank-free under actual 7+4: enumerate physical pure 7 from exact small-quad
calibration-gauge zero patterns in opposite bank. Safe affine screen first."""
from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
from itertools import combinations,product
from math import lcm
from fractions import Fraction as F
from collections import Counter
import subprocess,tempfile,json
S=list(zip(*data0()[0]));V0=ref(S)[0];V=[tuple(u[i]for i in V0)for u in S];K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];Gp=tuple(tuple(g)for g,t in Gp)
def ib(x):return [j for j in range(x.bit_length())if x>>j&1]
def im(x,g):return sum(1<<g[j]for j in ib(x))
def sc(v,q):return tuple(mul(x,q)for x in v)
def mn(a,b):return a if sign(sub(a,b))<=0 else b
def de(a,b):return tuple(sub(x,y)for x,y in zip(a,b))
def dot(a,b):return sumq(mul(x,y)for x,y in zip(a,b))
def box(f):
 J=ib(f);L=ker(list(zip(*(V[j]for j in J))));assert len(L)==1;p=L[0]
 Y=[i for i,q in enumerate(p)if sign(q)==sign(p[0])];N=[i for i in range(4)if i not in Y];assert len(Y)==len(N)==2
 C=[sc(S[J[j]],div(p[j]if j in Y else neg(p[j]),p[0]))for j in (*Y[:1],*N,*Y[1:])]
 a,b,c,d=C
 u=list(map(mn,a,c));v=list(map(mn,b,d));x=de(a,u)
 z=list(map(mn,u,v));R=[i for i,w in enumerate(z)if w!=O]
 v=[dot(x,[(q,0)for q in row])for row in A]
 return z,R,v
D=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text())['4'];orbs=[f for f in D if f==min(im(f,g)for g in Gp)]
print('pure native small4 orbits',len(orbs),[(f,120//sum(im(f,g)==f for g in Gp))for f in orbs],flush=True)
if __name__=='__main__':
 all0=[]
 with tempfile.TemporaryDirectory(prefix='ico_q7_raw_banks_')as d:
  exe=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_q7_small4_sparse_gauge.cpp','-o',exe],check=True)
  for f in orbs:
   z,R,v=box(f);d0=lcm(*(t.denominator for b in v for t in b))
   I=[f,len(R),*(a for e in K for a in e),*(a for row,b in zip(A,v)for a in [*(row[j]for j in R),*(int(t*d0)for t in b)])]
   print('small 4 mask',f,ib(f),'common gauge raw coords',R,'coeff rank',len(ref([[(a[j],0)for j in R]for a in A])[0]),flush=True)
   F0=subprocess.run([exe],input=' '.join(map(str,I))+'\n',text=True,capture_output=True,check=True)
   print(F0.stderr.strip(),flush=True)
   Q0=set(map(int,F0.stdout.split()));G0=[g for g in Gp if im(f,g)==f];J=[g for g in Q0 if min(im(g,p)for p in G0)==g]
   assert all(im(q,p)in Q0 for q in J for p in G0)
   print('small4 conditional true large7 pure orbit count',len(J),'total',len(Q0),flush=True)
   all0.extend((f,q)for q in sorted(J))
 print('all exact affine raw small4 and disjoint pure seven failures',len(all0),flush=True)
 (P/'t11_q7_small4_sparse_gauge_candidates.json').write_text(json.dumps(all0,separators=(',',':'))+'\n')
