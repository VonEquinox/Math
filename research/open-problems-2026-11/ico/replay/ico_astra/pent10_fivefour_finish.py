"""Genuine 31 labelled facets and native edges, entirely independent dense SAT verifies any remaining 30-slot omission vector. If seven short circuits are chosen, only six must avoid the removed pentagon; the optional seventh is not forced outside it."""
from pathlib import Path
import subprocess,sys,time,itertools,tempfile,os
from itertools import combinations
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')]
from reflection_search import fs
O=Path('/tmp/ico_punc9');D=h/'pent10_fivefour'
def sat(C):
 G=[set(u)for u in fs[1:]];F=[sum(1<<j for j in u)for u in G]
 src={sum(1<<j for j,c in enumerate(C)if c&~m==0)for m in range(1024)};edges={u for u in src if u.bit_count()==2};source=[sorted(u for u in src if u.bit_count()==m.bit_count())for m in F]
 K=itertools.count(1);X=[[next(K)for j in range(30)]for v in range(30)];Y=[[next(K)for u in a]for a in source];Q=[]
 for t in (*X,*zip(*X),*Y):
  Q.append(tuple(t));Q.extend((-a,-b)for a,b in combinations(t,2))
 short=[k for k,c in enumerate(C)if c.bit_count()<=3];assert len(short)in(6,7)
 if len(short)==6:
  for j in fs[0]:
   for k in short:Q.append((-X[j][k],))
 else:Q.extend((-X[j][k],-X[jj][kk])for j,jj in combinations(fs[0],2)for k in short for kk in short if k!=kk)
 for j,f in enumerate(F):
  for v in G[j]:
   for k in range(30):Q.append(tuple([-X[v][k],*[l for l,w in zip(Y[j],source[j])if w>>k&1]]))
  for y,m in zip(Y[j],source[j]):
   for k in range(30):
    if m>>k&1:Q.append(tuple([-y,*[X[v][k]for v in G[j]]]))
 for v,u in combinations(range(30),2):
  if sum(v in f and u in f for f in G)<2:continue
  for k in range(30):Q.append(tuple([-X[v][k],*[X[u][j]for j in range(30)if ((1<<j)|(1<<k))in edges]]))
 with tempfile.TemporaryDirectory()as path:
  path=Path(path);f=path/'d';dr=path/'p';f.write_text(f'p cnf {next(K)-1} {len(Q)}\n'+''.join(' '.join(map(str,q))+' 0\n'for q in Q))
  p=subprocess.run([h.parent/'ico_mining/external/Cadical/build/cadical',f,dr],capture_output=True)
  if p.returncode==10:return False
  assert p.returncode==20;p0=h.parent/'ico_mining/external/drat-trim/drat-trim'
  if not p0.exists():p0=Path('/tmp/ico_drattrim')
  r=subprocess.run([p0,f,dr,'-f'],capture_output=True);assert b'VERIFIED'in r.stdout
 return True
def exe():
 s=(h/'facet_puncture_reverse_flags.cpp').read_text().replace('31','30').replace('for(int u=30;u>=0;u--)','for(int u=29;u>=0;u--)')
 s=s.replace(' for(int rd=0;',' if(count_if(C.begin(),C.end(),[](int m){return pc(m)<4;})==6)for(int u:{'+','.join(map(str,fs[0]))+'})for(int i=0;i<30;i++)if(pc(C[i])<4)dom[u]&=~(1u<<i);\n for(int rd=0;')
 s=s.replace('#include<bits/stdc++.h>', '\n'.join('#include <'+v+'>' for v in 'iostream fstream vector cstdint algorithm cassert set map string'.split()));p=D/'reverse_fivefour.cpp';e=O/'rev_fivefour';p.write_text(s);subprocess.run(['g++','-O2','-std=c++17',p,'-o',e],check=True)
def go(k):
 f=D/f'weakstar{k}.log'
 while 'PASS'in f.read_text().splitlines()[:1] and False:pass
 while not any(l.startswith('PASS')for l in f.read_text().splitlines()):time.sleep(.5)
 L=[tuple(map(int,l.split()[1:]))for l in f.read_text().splitlines()if l.startswith('OPEN_MASK')]
 A={int(q[0]):list(map(int,q[7:]))for l in(D/'shape_top.dat').open()if(q:=l.split())};T=[]
 for i,m in L:
  C=[a for j,a in enumerate(A[i])if not(m>>j&1)];assert len(C)==30;T.append(C)
 fp=O/f'fivefour_{k}.dat'
 with fp.open('w')as out:
  print(1,file=out);print(31,*[sum(1<<x for x in t)for t in fs[1:]],file=out);print(len(T),file=out)
  for j,C in enumerate(T):print(j,*C,file=out)
 R=subprocess.run([O/'rev_fivefour',fp,'x'],capture_output=True,text=True,check=True)
 js=[int(l.split()[1])for l in R.stdout.splitlines()if l.startswith('OPEN')]
 print('PASS reverse incidence, tested',len(L),'still after flags',len(js),flush=True)
 g=0
 for j in js:
  q=sat(T[j]);print('DRAT_VERIFIED'if q else'PHYS_OPEN',*L[j],flush=True);g+=not q
 print('PASS geometry shard',k,'raw',len(L),'reverse',len(js),'SAT',g,flush=True)
if __name__=='__main__':
 if sys.argv[1]=='--build':exe()
 else:go(int(sys.argv[1]))
