"""Cold end-to-end proof for the all-four-graphs 8-row obstruction and the all-four-graphs 9-row obstruction. Does not require a floating solver or its results. The sole stored proof inputs are actual previous catalogues and 10+22+11 integer nonnegative price vectors. Always use a fresh output directory. Optional second argument = verified 1490-normal file by seven19_triple_loss_input; optional third = directory containing any pre-generated graph .raw needed for the independent integer geometry/price recheck."""
from pathlib import Path
import sys,os,subprocess,numpy as np
from seven19_eight_response import make
from seven19_response_rank_input import go as rank_input
from seven19_trigger_breakpoints import test as breakpoints
from seven19_eight_native import setup
P=Path(__file__).resolve().parent;C=P/'certificate_examples';graph=[186679296,220266496,57671680,178388992]
def run(dd,base=None,rawdir=None):
 z=Path(dd).resolve();z.mkdir(parents=True,exist_ok=True);assert not (z/'input').exists();env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def cm(a):
  p=subprocess.run(list(map(str,a)),cwd=z,env=env,check=True,stdout=subprocess.PIPE,text=True);print(p.stdout,end='',flush=True);return p.stdout
 def exe(n,s):
  x=z/n;cm(['c++','-O2','-std=c++17',P/s,'-o',x]);return x
 if base is None:
  from seven19_five_graph_replay import run as allfreq
  from seven19_triple_loss_input import run as normalize
  allfreq(z,[]);base=z/'normals.in';normalize('P',z/'walsh-q',z/'p5spectra',base)
 else:base=Path(base).resolve()
 if rawdir:rawdir=Path(rawdir).resolve()
 local=exe('real-local','seven19_response_local.cpp');alt=exe('real-other','seven19_response_local_independent.cpp');rk=exe('subrank','seven19_response_rank.cpp');orig=exe('native','seven19_eight_native.cpp');check=exe('verify','seven19_response_price_verify.cpp');lo=z/'eight';lo.mkdir();cm([sys.executable,P/'seven19_fourfold_local.py',lo]);make(lo,graph)
 for g,n,u,v in zip(graph,[480,0,28350,28896],[120,0,499,2048],[16,0,22,230]):
  ri=z/f'r8-{g}';rank_input(ri,g,6);breakpoints(g,ri/'input');t=cm([rk,ri]);assert f'labelled {n} group reps {u} pass all 1701 sections {v}'in t;assert (lo/f'{g}.need').stat().st_size==127*v
 cm([local,lo,6,*graph]);out=cm([alt,lo,6,*graph]);assert all(f'{g} local contradictions {v} passed onwards {w}'in out for g,v,w in zip(graph,[16,0,22,220],[0,0,0,10]))
 def terminal(g,where,pref,left,source,price,expect):
  atlas=(rawdir/f'{g}.raw') if rawdir and(rawdir/f'{g}.raw').exists()else z/f'{g}.raw'
  own=atlas.parent==z and not atlas.exists()
  if own:setup(z,g,base);cm([orig,z/f'{g}.native-in',atlas])
  out=cm([check,source,atlas,C/price,where,pref,left]);assert expect in out
  if own:atlas.unlink() # only this reconstruction, after full exact validation
 terminal(178388992,lo,'178388992',6,z/'r8-178388992/input','seven19_double_star_eight10.txt','10 / 10 raw 8811845 min strict positive gap 1513')
 for g,n,nb,n3,n4 in [(186679296,793848,200172,1677,22),(220266496,2357352,202248,665,0),(57671680,24157665,403874,328,0),(178388992,17503728,1113897,2232,12)]:
  ri=z/f'nine-{g}';rank_input(ri,g,5);breakpoints(g,ri/'input');t=cm([rk,ri]);assert f'labelled {n} group reps {nb} pass all 1701 sections {n3}'in t;cm([sys.executable,P/'seven19_fourfold_local.py',ri]);cm([local,ri,5,'x']);t=cm([alt,ri,5,'x']);assert f'local contradictions {n3-n4} passed onwards {n4}'in t
  if g==186679296:terminal(g,ri,'x',5,ri/'input','seven19_arm311_nine22.txt','22 / 22 raw 8793608 min strict positive gap 799')
  if g==178388992:terminal(g,ri,'x',5,ri/'input','seven19_double_star_nine11.txt','12 / 12 raw 8811845 min strict positive gap 1108')
 print('PASS: every possible five-cut graph needs >=10 original responding sheets, and no nine original noncuts can supply the five real quotient demands jointly. No global seven-dimensional exact covering number was inferred.',flush=True)
if __name__=='__main__':run(*sys.argv[1:])
