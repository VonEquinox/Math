"""Audit completeness of the eight-direction N=33 atlas AND, optionally, redo it from scratch. The earlier unquotiented-by-source-swap atlas is monitored separately and never called a completed second algorithm before its last shard is actually complete."""
from pathlib import Path
from collections import Counter
from math import comb
import sys,tempfile,subprocess
from concurrent.futures import ThreadPoolExecutor
h=Path(__file__).resolve().parent
def run():
 S={int(q[0])for l in(h/'eight_reduced_30.dat').open()if(q:=l.split())and q[4]=='33'};assert len(S)==7724
 def digest(f):
  a=[list(map(int,t.split()))for t in f.read_text().splitlines()];assert all(len(v)==6 and v[1]==0 and v[3]==v[4]for v in a);assert len({v[0]for v in a})==len(a);return {r[0]for r in a},sum(r[4]for r in a)
 count=0;weak=0
 for j in range(3):
  p=h/f'eight_medial_orbit33_{j}.dat';ss,n=digest(p);assert ss=={i for i in S if i%3==j}and 'PASS'in p.with_suffix('.log').read_text();count+=n
  q=h/f'eight_medial_final33_{j}.dat'
  if q.exists():weak+=sum(t.endswith('\n')and t.split()[1]=='0'for t in q.read_text().splitlines(keepends=True))
 assert count==79879
 print('PASS complete original six-dimensional eight-direction N=33 layer:',len(S),'charts,',comb(33,3),'unreduced possible omissions each,',len(S)*comb(33,3),'total; after safe quotient/short/plane and actual facet-link arc tests',count,'native incidence matching branches ruled out; whole layer closed. Distinct unquotiented weak-algorithm completed-so-far',weak,'of',len(S),flush=True)
 if '--redo'in sys.argv:
  with tempfile.TemporaryDirectory(prefix='m33_')as tx:
   x=Path(tx);b=x/'native';subprocess.run(['g++','-O3','-std=c++17',h/'eight_medial_orbit_atlas.cpp','-o',b],check=True)
   def r(j):
    t=x/f'n{j}';subprocess.run([b,h/'eight_reduced_30.dat',t,'33',str(j),'3','750000',h/'eight_sign_three.dat','0','151196'],check=True);assert digest(t)==digest(h/f'eight_medial_orbit33_{j}.dat')
   with ThreadPoolExecutor(max_workers=3)as pp:list(pp.map(r,range(3)))
  print('PASS fully recomputed all three 33-circuit native shards.',flush=True)
if __name__=='__main__':run()
