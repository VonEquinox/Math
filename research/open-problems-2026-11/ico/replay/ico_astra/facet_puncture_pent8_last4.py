"""Unpruned independent one-shot facet-trace SAT on four residuals from the SECOND implementation. True chosen 30-circuit bijection, complement membership, explicit source coordinate-face incidence, independent edge pinning. No domains from the primary solver."""
import sys
from pathlib import Path
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')]
from reflection_search import fs
from itertools import combinations
import itertools,tempfile,subprocess
O=Path('/tmp/ico_punc9');D=h/'puncture10'
def go():
 Z={int(l.split()[1])for l in(D/'pent8_alt889.log').open()if l.startswith('OPEN')};assert len(Z)==4;T={int(row[0]):list(map(int,row[1:]))for l in (O/'pent8last889.dat').open()if len(row:=l.split())==31 and int(row[0])in Z}
 G=[set(u)for u in fs[1:]];F=[sum(1<<j for j in u)for u in G];sources={int(m[0])for m in T.items()};assert sources==Z
 for i,C in T.items():
  p=[1<<j for j in range(30)];src={sum(1<<j for j,c in enumerate(C)if c&~m==0)for m in range(1024)};edges={u for u in src if u.bit_count()==2};source=[sorted(u for u in src if u.bit_count()==m.bit_count())for m in F]
  K=itertools.count(1);X=[[next(K)for j in range(30)]for v in range(30)];Y=[[next(K)for u in a]for a in source];Q=[]
  for t in (*X,*zip(*X),*Y):
   Q.append(tuple(t));Q.extend((-a,-b)for a,b in combinations(t,2))
  for j in fs[0]:
   for k,c in enumerate(C):
    if c.bit_count()<=3:Q.append((-X[j][k],))
  for j,f in enumerate(F):
   for v in range(30):
    if not f>>v&1:continue
    for k in range(30):Q.append(tuple([-X[v][k],*[l for l,w in zip(Y[j],source[j])if w>>k&1]]))
   for y,m in zip(Y[j],source[j]):
    for k in range(30):
     if m>>k&1:Q.append(tuple([-y,*[X[v][k]for v in G[j]]]))
  for v,u in combinations(range(30),2):
   if sum(v in f and u in f for f in G)<2:continue
   for k in range(30):Q.append(tuple([-X[v][k],*[X[u][j]for j in range(30)if ((1<<j)|(1<<k))in edges]]))
  with tempfile.TemporaryDirectory()as path:
   path=Path(path);f=path/'d';dr=path/'p';f.write_text(f'p cnf {next(K)-1} {len(Q)}\n'+''.join(' '.join(map(str,q))+' 0\n'for q in Q))
   p=subprocess.run([h.parent/'ico_mining/external/Cadical/build/cadical',f,dr],capture_output=True);assert p.returncode==20,(i,p.returncode)
   chk=h.parent/'ico_mining/external/drat-trim/drat-trim'
   if not chk.exists():chk=Path('/tmp/ico_drattrim')
   if not chk.exists():chk=next(h.parent.glob('**/drat-trim/drat-trim'))
   r=subprocess.run([chk,f,dr,'-f'],capture_output=True);assert b'VERIFIED'in r.stdout
  print('PASS fresh full native facet+edge sparse encoding DRAT verified',i,len(Q),flush=True)
if __name__=='__main__':go()
