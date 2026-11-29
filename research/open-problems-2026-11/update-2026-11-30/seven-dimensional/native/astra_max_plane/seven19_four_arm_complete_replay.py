"""Rebuild the seven-dimensional four-arm cut graph proof. No numerical optimization or solver. Optional arguments are a validated 1490-type aggregate normal file, and this graph's 8,700,229-record physical price catalogue. By default recomputes both. --quick permits sound 3D geometric prefix pruning for the 978,756,660 rank-10 count, with identical terminal physical set. --labelled also repeats the critical ranks 10/11 without any graph quotient and with a different traversal; significantly slower."""
from pathlib import Path
import os,sys,subprocess
from seven19_response_rank_input import go as make
from seven19_rank_no_group import go as strip
from seven19_response_bounds import make as powers
from seven19_response_minimal_terminal import check as minimal
from seven19_trigger_breakpoints import test as verify_sources
from seven19_eight_native import setup
P=Path(__file__).resolve().parent;C=P/'certificate_examples';G=220266496
def run(path,base=None,atlas=None,labelled=False,quick=False):
 z=Path(path).resolve();assert not z.exists()or not any(z.iterdir());z.mkdir(parents=True,exist_ok=True);env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
 def cm(args):
  w=subprocess.run([str(i)for i in args],cwd=z,env=env,stdout=subprocess.PIPE,text=True,check=True).stdout;print(w,end='',flush=True);return w
 def cc(a,b):
  e=z/a;cm(['c++','-O3','-std=c++17',P/b,'-o',e]);return e
 if base is None:
  from seven19_five_graph_replay import run as orig
  from seven19_triple_loss_input import run as nor
  orig(z,[]);base=z/'normals';nor('P',z/'walsh-q',z/'p5spectra',base)
 else:base=Path(base).resolve()
 if atlas is None:
  setup(z,G,base);atlas=z/'native.raw';cm([cc('origin','seven19_eight_native.cpp'),z/f'{G}.native-in',atlas])
 else:atlas=Path(atlas).resolve()
 cnt=cc('unpruned','seven19_response_rank.cpp');early=cc('bounded','seven19_response_rank_early.cpp');lc=cc('true4D','seven19_response_local.cpp');ac=cc('true4D-independent','seven19_response_local_independent.cpp');ver=cc('true7D','seven19_response_price_verify.cpp')
 main=z/'3D';powers(main)
 def local(d,L,n):
  cm([sys.executable,P/'seven19_fourfold_local.py',d]);cm([lc,d,L,'x']);out=cm([ac,d,L,'x']);assert f'local contradictions {n} passed onwards 0' in out
 for k,raw,nr,n3 in [(8,0,0,0),(9,2357352,202248,665),(10,978756660,81870144,1),(11,None,None,0)]:
  d=z/f'r{k}';left=14-k;make(d,G,left);verify_sources(G,d/'input')
  for q in main.iterdir():os.link(q,d/q.name)
  if k<=10 and (not quick or k<10):
   w=cm([cnt,d]+(['minimal']if k==10 else []));assert f'labelled {raw} group reps {nr} pass all 1701 sections {n3}'in w
  else:
   w=cm([early,d,'minimal']);assert f'pass all 1701 sections {n3}'in w
  if n3:local(d,left,n3)
  if labelled and k>=10:
   d2=z/f'all-labels{k}';d2.mkdir();strip(d/'input',d2/'input');os.link(d/'qsub',d2/'qsub')
   for f in main.iterdir():os.link(f,d2/f.name)
   w=cm([early,d2,'minimal','reverse']);n=12 if k==10 else 0;assert f'pass all 1701 sections {n}'in w
   if n:local(d2,left,n)
 f=z/'after46';w=cm([ver,z/'r9/input',atlas,C/'seven19_four_arm_all46.txt',f]);assert 'open canonical 5528 of 8882 labelled 60303 min strict integer gap 1'in w and 'raw planes 8700229'in w
 assert f.read_bytes()==(C/'seven19_four_arm_survivors5528.tsv').read_bytes();bad,ccs,lab=minimal(z/'r9/input',f,12);assert not bad and [ccs[i,True]for i in(9,10,11)]==[406,967,460]
 print('PASS entire four-arm graph (2,1,1,1) is impossible for nineteen ordinary seven-dimensional hyperplanes covering seven times.')
if __name__=='__main__':
 a=sys.argv[1:];f='--labelled'in a;q='--quick'in a
 if q:a.remove('--quick')
 if f:a.remove('--labelled')
 run(*a,labelled=f,quick=q)
