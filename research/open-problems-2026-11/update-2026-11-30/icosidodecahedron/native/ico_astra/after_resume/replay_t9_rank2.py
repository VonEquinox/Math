#!/usr/bin/env python3
"""Rebuild physical coefficients, common-six-span witness, and every raw
t=9,s=2 grouped support chart; no writes to the pinned checkout."""
from pathlib import Path
from itertools import product,combinations
from collections import Counter
import json,sys,os,tempfile,subprocess
P=Path(__file__).resolve().parent
H=Path(os.getenv('ICO_BASE',str(P.parent.parent/'verified_math_archive/research/open-problems-2026-11/ico/replay/ico_astra'))).resolve()
sys.path[:0]=[str(H),str(H.parent/'ico_mining')]
from native_graph_disconnected_k2_types import load,getray
from sympy import Matrix
u=Path('/tmp/ico9sixpure/elevenCoords');u.parent.mkdir(exist_ok=True)
if not u.exists():subprocess.run(['g++','-O2','-std=c++17',H/'original_gamma_rays_coords.cpp','-o',u],check=True)
R0,mask=getray(0);idx=[i for i,c in enumerate(mask)if c];R=Matrix([R0[i]for i in idx]).T
assert len(mask)==54 and len(idx)==12 and R.rank()==7 and all(mask[i].bit_count()==10 for i in idx)
sl=load(False);W=[Matrix([[z[k]for z in r]for r in sl])for k in (0,1)]
S=[];X=[]
for j in range(30):
 I=[a for a,i in enumerate(idx)if mask[i]>>j&1];assert len(I)==4
 r=R[:,I];assert r.rank()==4
 a,b=[r.gauss_jordan_solve(w[:,j])[0]for w in W];v=[-1]*12
 for i,s,t in zip(I,a,b):assert(s,t)in[(4,0),(0,4)];v[i]=int(t==4)
 S.append(sum(1<<i for i in I));X.append(v)
assert [[s,*x]for s,x in zip(S,X)]==[list(map(int,l.split()))for l in (H/'nativeGraph/globalBalancedExponent.dat').read_text().splitlines()]
pair=[(i,j)for i,j in combinations(range(12),2)if not mask[idx[i]]&mask[idx[j]]]
assert len(pair)==6 and len({i for p in pair for i in p})==12
v={tuple(R[:,i]+R[:,j])for i,j in pair};assert len(v)==1
v=Matrix(next(iter(v)));assert all(w*Matrix([1]*30)==120*v for w in W)
Sg=set()
for xx in product((-1,0,1),repeat=6):
 if not any(xx):continue
 a=[0]*12
 for (i,j),v in zip(pair,xx):a[i]=v;a[j]=-v
 if all((v:={a[i]for i in range(12)if s>>i&1})=={0}or{-1,1}<=v for s in S):Sg.add(tuple(a))
assert len(Sg)==122
rep=json.loads((H/'nativeGraph/globalBalancedLinearRank6Price.json').read_text())
E=[(i,j)for i in range(12)for j in range(30)if S[j]>>i&1]
U=[mask[i]for i in idx];G=[]
for p in (H/'eleven_native/H3target.dat').read_text().splitlines():
 p=list(map(int,p.split()));assert sorted(p)==list(range(30))
 g=[U.index(sum(1<<p[j]for j in range(30)if b>>j&1))for b in U];assert all(X[j][i]==X[p[j]][g[i]]for j in range(30)for i in range(12));G.append(g)
seen=set()
for d in rep:
 q=d['q'];o=set()
 for g in G:
  for e in (-1,1):
   a=[0]*12
   for i in range(12):a[g[i]]=q[i]*e
   o.add(tuple(a))
 assert o<=Sg and not seen&o and len(o)==d['orb'];seen|=o
 e=[(i,j)for (i,j),w in zip(E,d['w'])if w==10000000];assert len(e)>=16
 for m in range(1,4096):
  c={q[i]for i in range(12)if m>>i&1}
  if c=={0}or{-1,1}<=c:assert sum(m>>i&1 and m&S[j]==m for i,j in e)<=1
 print('rank-six orbit, one-per-source true marks',len(o),len(e),flush=True)
assert seen==Sg
print('PASS vanishing-functional rigid rank-six price ≥16',flush=True)
C=Counter()
for d in product((0,1),repeat=8):
 if not any(d):continue
 axes=[0]
 for e in d:axes.append(axes[-1]+e)
 for s in product((1,-1),repeat=9):
  if any(axes[i]==axes[i+1]and s[i]<s[i+1]for i in range(8)):continue
  p=Counter(axes[i]for i,j in combinations(range(9),2)if axes[i]==axes[j]and s[i]!=s[j]);m=sum(p.values())
  if m<6 or any(axes.count(i)>4 and m-x<=3 for i,x in p.items()):continue
  n=m
  for i,j,k in combinations(range(9),3):
   ds=[s[a]*s[b]*(axes[b]-axes[a])for a,b in [(i,j),(j,k),(k,i)]]
   n+=min(ds)>0 or max(ds)<0
  if n>=14:C[tuple(sorted(p.values(),reverse=True)),n]+=1
assert C=={((4,2),14):44,((4,2),15):16,((4,2),16):24,((3,3),15):6,((4,1,1),15):24,((2,2,2),15):2},C
print('PASS 116 oriented rank-two signed charts',dict(C),flush=True)
with tempfile.TemporaryDirectory(prefix='ico_t9r2_')as d:
 f=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'replay_t9_support.cpp','-o',f],check=True)
 subprocess.run([f],input=' '.join(map(str,S))+'\n',text=True,check=True)
print('PASS t=9 residual rank two excluded',flush=True)
