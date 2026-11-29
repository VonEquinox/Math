"""A conservative finite Boolean model for t11,s2,left-rank8,N19 (9,4),
physical q16 only. Every atom is the support of one true raw circuit shape.
No DRAT/solver output is evidence without independent proof verification."""
from real_rays import *
from original_eleven_cone_game import A
from itertools import combinations
from pathlib import Path
import json,sys,os,tempfile,subprocess
S,_=data0();SR=[sum(1<<i for i,z in enumerate(v)if z!=O)for v in zip(*S)]
with tempfile.TemporaryDirectory(prefix='ico_n19_q16_primitive_')as d:
 ex=Path(d)/'r';subprocess.run(['g++','-O2',H/'original_gamma_rays_coords.cpp','-o',ex],check=True)
 n,_,_,*x=map(int,subprocess.run([ex],input=' '.join(map(str,[len(A),*(k for r in A for k in r)]))+'\n',text=True,capture_output=True,check=True).stdout.split())
 assert n==54; B0=[tuple((y,0)for y in x[33*i+1:33*i+33])for i in range(n)if any(x[33*i]&~u==0 for u in SR)];assert len(B0)==12
D=json.loads((P/'q16_theta_ray_lift.json').read_text());K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
R0=[tuple(sumq(mul(a,b)for a,b in zip(x,[tuple(Q(t)for t in y)for y in c]))for x in zip(*B0))for _,c in D['R']]
assert len(R0)==16 and all(sign(x)>=0 for a in R0 for x in a)
R=[sum(1<<i for i,v in enumerate(a)if v!=O)for a in R0];L=[a[-2]for a in D['L']];U=[a[-1]for a in D['L']];C={}
for b in U:
 for t in range(1,1<<16):
  if t&b!=t or t in C:continue
  x=0
  for j in range(16):
   if t>>j&1:x|=R[j]
  C[t]=x
assert len(C)==110
T=sorted(C);T.append(0)
P0=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text());mode=int(sys.argv[1])if len(sys.argv)>1 else 0
F=[q for r in ('2','3','4')for q in P0[r]if mode==0 or int(r)==mode]
if mode==4:
 allowed={int(t)for t in (P/'t11_q16_four_anchor_budget_19_survivors.dat').read_text().split()};assert len(allowed)==38
 F=[q for q in F if q in allowed]
J=[[i,j+3]for i in range(3)for j in range(3)]+[[i+6,j+8]for i in range(2)for j in range(2)]+[[i,j+6,10]for i in range(3)for j in range(2)]
assert len(J)==19
class CNF:
 def __init__(self):self.n=0;self.r=[];self.T=self.v();self.add(self.T)
 def v(self):self.n+=1;return self.n
 def add(self,*r):
  u=set(r)
  if self.T in u or any(-x in u for x in u):
   # The first positive singleton is the defining clause of T.
   if not self.r and u=={self.T}:self.r.append((self.T,))
   return
  u.discard(-self.T);self.r.append(tuple(sorted(u,key=lambda x:(abs(x),x))))
 def eo(self,X):
  self.add(*X)
  if len(X)<=1:return
  S=[self.v()for _ in X[:-1]]
  for a,b in zip(S,S[1:]):self.add(-a,b)
  for x,s in zip(X[:-1],S):self.add(-x,s)
  for x,s in zip(X[1:],S):self.add(-x,-s)
 def OR(self,z,X):
  self.add(-z,*X)
  for x in X:self.add(z,-x)
 def count(self,X,k):
  T=self.T;Q=[T,*([-T]*k)]
  for x in X:
   U=[T,*[self.v()for _ in range(k)]]
   for j in range(1,k+1):
    a,b,c=U[j],Q[j],Q[j-1]
    self.add(-b,a);self.add(-c,-x,a);self.add(-a,b,c);self.add(-a,b,x)
   Q=U
  return Q
 def write(self,p):
  with p.open('w')as f:
   print(f'p cnf {self.n} {len(self.r)}',file=f)
   for r in self.r:print(*r,0,file=f)
E=CNF()
U0=[[E.v()for _ in range(32)]for _ in range(11)]
for v in U0:E.add(*v)
G=[[E.v()for _ in range(32)]for _ in J]
V=[[E.v()for _ in T]for _ in J]
for f,(i,g,v)in enumerate(zip(J,G,V)):
 for j in range(32):E.OR(g[j],[U0[k][j]for k in i])
 E.eo(v)
 for a,z in zip(T,v):
  if not a:continue
  for j in range(32):E.add(-z,g[j]if C[a]>>j&1 else -g[j])
fa=[E.v()for j in range(30)];fs=[E.v()for j in range(30)];sigma=[E.v()for j in range(30)]
for x,y in zip(fa,fs):E.add(-x,-y)
F0=[E.v()for _ in F];E.eo(F0)
for z,f in zip(F0,F):
 for j,y in enumerate(fs):E.add(-z,y if f>>j&1 else -y)
E.add(-E.count(fa,10)[10]);E.add(E.count(fa+fs,11)[11]);E.add(E.count(fa,7)[7])
# No bridge in either literal scalar conservation support.
for w in range(1,32):
 j=[i for i,(a,b)in enumerate(K)if bool(w>>a&1)!=bool(w>>b&1)]
 for i in j:E.add(-fa[i],*[fa[k]for k in j if k!=i])
for k in range(6):E.add(*(x[i]for i,e in enumerate(K)if k in e for x in (fa,fs)))
for j,a in enumerate(A):
 u,v=fa[j],fs[j];sg=sigma[j]
 for i,r in enumerate(U0):
  X=[q for q,c in zip(r,a)if c>0];Y=[q for q,c in zip(r,a)if c<0]
  # On zero A_j require no one-sided nonzero support. On a real failure
  # lying off its own kernel, a shared sign across all raw factors is
  # necessary; singleton sign is opposite the matched positive side.
  active_v=v if i<6 else u if i<10 else None
  active0=[active_v]if active_v is not None else [u,v]
  for x in X:E.add(*active0,-x,*Y)
  for y in Y:E.add(*active0,-y,*X)
  plus=(i<3 or 6<=i<8)
  for act in active0:
   E.add(-act,-sg,*(X if plus else Y))
   E.add(-act,sg,*(Y if plus else X))
for j,(lo,up) in enumerate(zip(L,U)):
 for r in range(16):
  if not(lo>>r&1):continue
  valid=[k for k,m in enumerate(T)if m&up==m and m>>r&1];assert valid
  E.add(*(a[k]for a in V for k in valid))
  E.add(-fa[j],*(V[i][k]for i in range(9)for k in valid))
  E.add(-fs[j],*(V[i][k]for i in range(9,13)for k in valid))
out=Path(f'/tmp/euler_rank8_n19_q16_s{mode}.cnf');E.write(out)
print('necessary q16 Boolean model',mode,'native small choices',len(F),'types',len(T),'vars',E.n,'clauses',len(E.r),str(out),flush=True)
(P/f't11_rank2_rank8_n19_q16_sat_variables_s{mode}.json').write_text(json.dumps(dict(raw=U0,fa=fa,fs=fs,coef=V,types=T),separators=(',',':'))+'\n')
