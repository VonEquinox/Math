from collections import Counter
from itertools import combinations
from pathlib import Path
import sys,tempfile,json,subprocess
from real_rays import *
from refined_cnf import load
S=load(False);W=[list(r)for r in zip(*S)];p=ref(W)[0];assert len(p)==4
W=[[r[i]for i in p]for r in W];Q=[]
for I in combinations(range(30),3):
 m=sum(1<<j for j in I)
 if any(k&m==m for k in Q):continue
 X=ker([W[j]for j in I]);assert len(X)==1;x=X[0]
 Q.append(sum(1<<j for j,y in enumerate(W)if sumq(mul(a,b)for a,b in zip(x,y))==O))
assert max(m.bit_count()for m in Q)==10
d=int(sys.argv[1])if len(sys.argv)>1 else 9
F={sum(1<<j for j in c)for q in Q if q.bit_count()>=d for c in combinations([j for j in range(30)if q>>j&1],d)}
assert len(F)=={8:270,9:60}[d]
G=[list(map(int,l.split()))for l in (H/'eleven_native/H3target.dat').read_text().splitlines()]
def pm(t,g):return sum(1<<g[j]for j in range(30)if t>>j&1)
def data(m):
 J=[j for j in range(30)if m>>j&1];C=[[r[j]for j in J]for r in S]
 Z=[(i,j)for i in range(32)for j in range(d)if C[i][j]!=O];d0=(1<<d)-1
 ca=[sum(1<<j for j in range(d)if r[j]!=O)for r in C];R=set()
 for i in range(1,d0+1):
  g0=[r for r,v in enumerate(ca)if v&i==i]
  if not g0:continue
  q=d0
  for j in g0:q&=ca[j]
  R.add(tuple(k for k,(a,b)in enumerate(Z)if a in g0 and q>>b&1))
 R=sorted(R)
 I=[tuple(s for s,(a,b)in enumerate(Z)if sign(sub(mul(C[i][j],C[a][b]),mul(C[i][b],C[a][j])))>0) for i,j in Z]
 return Z,R,I
with tempfile.TemporaryDirectory(prefix='ico_decagon_')as t:
 exe=Path(t)/'go';subprocess.run(['g++','-O3','-march=native',P/'cop_decagon_cover.cpp','-o',exe],check=True)
 while F:
  m=min(F);orb={pm(m,k)for k in G};assert orb<=F;F-=orb
  Z,R,I=data(m);aa=[]
  for v in R+I:aa.append([len(v),*v])
  text=lambda q:' '.join(map(str,[len(Z),len(R),q,*(i for v in aa for i in v)]))+'\n'
  out=subprocess.run([exe],input=text(0),text=True,capture_output=True,check=True).stdout.strip()
  print('scope',d,'mask',m,'H3 orbit',len(orb),'width-five support',out,flush=True)
  if int(out.split()[5]):continue
  o=subprocess.run([exe],input=text(1),text=True,capture_output=True,check=True).stdout.strip()
  print('scope',d,'mask',m,'width-six private pair',o,flush=True)
