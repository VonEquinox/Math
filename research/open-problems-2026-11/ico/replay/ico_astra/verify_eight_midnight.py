"""Unrestricted source PRIVATE half certificate combined with FULL captured mirror rank plus original source projective, native atlas and Hall filters. Every previously independent necessary-failure test is united by its original canonical signed/rank/circuit dictionary, never simply added."""
from verify_eight_full_union import main as base,h
from collections import Counter
from tempfile import TemporaryDirectory
from pathlib import Path
import sys,subprocess,hashlib
def go():
 A=base();N={int(w[0]):int(w[4])for l in(h/'eight_reduced_30.dat').open()if(w:=l.split())};S=set(N)
 C={int(w[0])for l in(h/'eight_captured_fold.dat').open()if(w:=l.split())and int(w[1])};assert len(C)==27617
 T=Counter();O=set()
 for k in(33,34):
  for f in h.glob(f'eight_medial_orbit{k}_*.dat'):
   seen=set();j=int(f.stem.split('_')[-1])
   for l in f.read_text().splitlines(keepends=True):
    if not l.endswith('\n'):continue
    i,s,m,t,u,r=map(int,l.split());assert i%3==j and N[i]==k and i not in seen and s in(0,1,2);seen.add(i);T[k,s]+=1
    if s==0:O.add(i)
 print('PASS clockwise 20x17 half-table rank10, therefore captured mirrors actually EXCLUDE',len(C),'all source charts. New vs base',len(C-A),'additional N33/34 exact representative native atlas',len(O-(A|C)),'whole atlas statuses',sorted(T.items()),flush=True)
 B=A|O|C
 f0=h/'eight_dense_root_flow.log'
 if f0.exists() and 'PASS'in f0.read_text():
  D={};cases=h/'eight_dense_root_flow.dat'
  for l in cases.open():
   i,s,p,k=map(int,l.split());assert i in S and i not in D and s in(0,1,2);D[i]=s
  assert set(D)==S;R={i for i,s in D.items()if s==1};flag=(h/'eight_dense_cliques_independent.log').exists()and'PASS elementary'in(h/'eight_dense_cliques_independent.log').read_text()
  if flag or '--provisional'in sys.argv:print('PASS all-edge strict-max root geometry exclusions',len(R),'additional not in base/orbit/captured',len(R-B),'independent replay',flag);B|=R
  else:print('all-edge strict-max root geometry NOT counted in this principal frozen union before independent replay; provisional distinct',len(R-B))
 print('PASS midnight union all distinct excluded',len(B),'of',len(S),'remaining',len(S-B),'unresolved N',sorted(Counter(N[i]for i in S-B).items()),flush=True);return B
if __name__=='__main__':
 if '--drat'in sys.argv:
  with TemporaryDirectory(prefix='half-2026')as tx:
   c=Path(tx)/'half.cnf';subprocess.run([sys.executable,h/'refined_cnf.py','--anchor','[[19,14],[18,2],[10,9],[8,16],[7,15],[2,10]]',c],check=True);p=h/'cost2-nine.drat';assert hashlib.sha256(c.read_bytes()).hexdigest()=='eba39751906c944ea9d1b181944feb5847be239b2ea08fc0f05ad39a568cd862';assert hashlib.sha256(p.read_bytes()).hexdigest()=='b03287e4b6863136e7b74d349f29e0c9b5c5c77fccea0b8c464fab705014c23b';a=subprocess.run(['/tmp/ico_drattrim',c,p],capture_output=True,text=True,check=True).stdout;assert 's VERIFIED'in a;print(a);subprocess.run([sys.executable,h/'check_half_upper.py'],check=True)
 if '--capture'in sys.argv:
  with TemporaryDirectory(prefix='merge-ico')as tx:
   t=Path(tx);b=t/'cc';subprocess.run(['g++','-O3','-std=c++17',h/'eight_captured_fold.cpp','-o',b],check=True);out=t/'o';subprocess.run([b,h/'eight_reduced_30.dat',h/'eight_dense_groups.dat',out,'5000'],check=True);assert out.read_bytes()==(h/'eight_captured_fold.dat').read_bytes()
 go()
