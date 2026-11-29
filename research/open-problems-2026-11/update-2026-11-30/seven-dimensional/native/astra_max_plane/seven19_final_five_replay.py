"""Proof of the two last five-cut graphs after the four-graph nine-row theorem. The latter has a separate self-contained end-to-end verifier seven19_response_subcover_replay.py. This one builds only small tables, no large raw angular catalogue. Optionally add --independent for a new exact geometry engine: branch on COMPLETE source bundles and grant the unselected source bundles independent best contributions on every physical point. The actual terminal options in every genuine 3-cube are still integer sheets. Optional positional normal file can replace a fresh generation of the 1490-normal aggregate."""
from pathlib import Path
import os,sys,subprocess
from seven19_response_rank_input import go as make
from seven19_response_bounds import make as powers
from seven19_layer_caps import run as layer
from seven19_response_minimal_terminal import check as test
from seven19_trigger_breakpoints import test as verify_sources
P=Path(__file__).resolve().parent;C=P/'certificate_examples'
def run(path,base=None,ind=False,which=0):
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
 early=cc('pruned','seven19_response_rank_early.cpp');lc=cc('four','seven19_response_local.cpp');ac=cc('four-split','seven19_response_local_independent.cpp');ver=cc('price','seven19_response_price_verify.cpp');other=cc('bundles','seven19_bundle_exact.cpp')if ind else None
 main=z/'3D';powers(main)
 for g,n10,nmask,price in[(57671680,92,32766,'seven19_cycle5_high3.txt'),(178388992,37,65518,'seven19_double_star_high20.txt')]:
  if which and which!=g:continue
  for k in (10,11,12):
   d=z/f'{g}-{k}';left=14-k;make(d,g,left);verify_sources(g,d/'input')
   for q in main.iterdir():os.link(q,d/q.name)
   w=cm([early,d,'minimal']);n=n10 if k==10 else 0;assert f'pass all 1701 sections {n}'in w
   if n:
    cm([sys.executable,P/'seven19_fourfold_local.py',d]);cm([lc,d,left,'x']);out=cm([ac,d,left,'x']);assert f'local contradictions {n} passed onwards 0'in out
   if k>=11 and ind:
    w=cm([other,d]);assert 'leaf selections passing all actual three-cubes 0'in w
   if k==12:
    caps=z/f'caps{g}';rr=z/f'high{g}';layer(base,C/price,caps);w=cm([ver,d/'input','@'+str(caps),C/price,rr]);assert 'raw planes -1'in w
    bad,_,_=test(d/'input',rr,13);assert not bad
  print('PASS entire original cut graph',g,'is excluded; the proof of the ranks 8/9 is the shared nine-source theorem.',flush=True)
if __name__=='__main__':
 a=sys.argv[1:];ind='--independent'in a
 if ind:a.remove('--independent')
 wh=[x for x in a if x.startswith('--graph=')];which=int(wh[0].split('=')[1])if wh else 0
 if wh:a.remove(wh[0])
 run(*a,ind=ind,which=which)
