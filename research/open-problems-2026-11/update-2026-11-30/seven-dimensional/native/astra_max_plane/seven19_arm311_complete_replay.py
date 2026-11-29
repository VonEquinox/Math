"""Standalone finite replay for the 3/1/1-arm graph, seven dimensions, nineteen real hyperplanes, multiplicity seven. No LP. Default recomputes the aggregate base of 1490 candidate normal orbits. Optional second argument: pre-verified Cramer aggregated-normal input. Optional third: existing original raw 8,793,608-row 7D catalogue for this graph. Peak scratch has one big native file; independent unpruned 260M exact set count may take several minutes."""
from pathlib import Path
import os,sys,subprocess,numpy as np
from seven19_response_rank_input import go as make
from seven19_eight_native import setup
from seven19_trigger_breakpoints import test as source_check
P=Path(__file__).resolve().parent;C=P/'certificate_examples';G=186679296
def run(path,base=None,reuse=None):
 z=Path(path).resolve();assert not z.exists()or not any(z.iterdir());z.mkdir(parents=True,exist_ok=True);env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
 def cm(args,out=None):
  u=subprocess.run([str(a)for a in args],cwd=z,env=env,stdout=subprocess.PIPE,text=True,check=True).stdout;print(u,end='',flush=True)
  if out:(z/out).write_text(u)
  return u
 def cc(n,s):
  j=z/n;cm(['c++','-O2','-std=c++17',P/s,'-o',j]);return j
 if base is None:
  from seven19_five_graph_replay import run as orig
  from seven19_triple_loss_input import run as nor
  orig(z,[]);base=z/'normals';nor('P',z/'walsh-q',z/'p5spectra',base)
 else:base=Path(base).resolve()
 if reuse is None:
  setup(z,G,base);atlas=z/'native.raw';cm([cc('origin','seven19_eight_native.cpp'),z/f'{G}.native-in',atlas])
 else:atlas=Path(reuse).resolve()
 cnt=cc('inventory','seven19_response_rank.cpp');lc=cc('true4D','seven19_response_local.cpp');ac=cc('true4D-independent','seven19_response_local_independent.cpp');ver=cc('true7D','seven19_response_price_verify.cpp')
 for K,total,orbs,n3,n4 in [(8,480,120,16,0),(9,793848,200172,1677,22),(10,260164824,65158623,117,0)]:
  d=z/f'L{K}';L=14-K;make(d,G,L);source_check(G,d/'input');o=cm([cnt,d]+(['minimal']if K==10 else[]));assert f'labelled {total} group reps {orbs} pass all 1701 sections {n3}'in o
  cm([sys.executable,P/'seven19_fourfold_local.py',d]);cm([lc,d,L,'x']);o=cm([ac,d,L,'x']);assert f'local contradictions {n3-n4} passed onwards {n4}'in o
  if K==9:
   o=cm([ver,d/'input',atlas,C/'seven19_arm311_nine22.txt',d,'x',L]);assert '22 / 22 raw 8793608 min strict positive gap 799'in o
 f=z/'after-249';o=cm([ver,z/'L9/input',atlas,C/'seven19_arm311_all249.txt',f]);assert 'open canonical 337 of 1007 labelled 1114 min strict integer gap 30'in o
 assert f.read_bytes()==(C/'seven19_arm311_integer_survivors337.tsv').read_bytes();q=np.loadtxt(f,dtype='i4');assert [int(np.sum(14-q[:,1]==s))for s in(8,9,10)]==[11,115,211]and np.max(14-q[:,1])==10
 print('PASS whole seven-dimensional three-arm (3,1,1) cut graph is impossible, including ordinary, unsaturated and all weight families; f(7,7) still undecided.',flush=True)
if __name__=='__main__':run(*sys.argv[1:])
