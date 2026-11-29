"""Small-scratch independent cold proof for BOTH last genuine five-cut graphs at all minimal ranks >=12. No LP, no SAT and no giant native file. Generates the exhaustive real 7D catalogue through an operating system pipe on the fly. For K<=11 the separate source/local-geometry replay applies. Optional 1490-normal aggregate after output path; optional --graph=<mask>."""
from pathlib import Path
import os,sys,subprocess
from seven19_response_rank_input import go
from seven19_trigger_breakpoints import test as sourcecheck
from seven19_layer_caps import run as layer
from seven19_combine_minimized import join
from seven19_response_minimal_terminal import check
from seven19_eight_native import setup
P=Path(__file__).resolve().parent;C=P/'certificate_examples'
def run(path,base=None,gfilter=0):
 z=Path(path).resolve();assert not z.exists()or not any(z.iterdir());z.mkdir(parents=True,exist_ok=True);env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def cm(a):
  u=subprocess.run([str(v)for v in a],cwd=z,env=env,capture_output=True,text=True,check=True);print(u.stdout+u.stderr,end='',flush=True);return u.stdout+u.stderr
 def cc(n,s):
  ex=z/n;cm(['c++','-O3','-std=c++17',P/s,'-o',ex]);return ex
 if base is None:
  from seven19_five_graph_replay import run as cramer
  from seven19_triple_loss_input import run as types
  cramer(z,[]);base=z/'confirmed-types';types('P',z/'walsh-q',z/'p5spectra',base)
 else:base=Path(base).resolve()
 atlas=cc('real-directions','seven19_eight_native.cpp');stream=cc('real-max','seven19_price_stream.cpp');ver=cc('integer-roles','seven19_response_price_verify.cpp');csp=cc('physical-bundles','seven19_bundle_exact.cpp')
 for g,nf,bank,sz,nmask in[(57671680,15,'seven19_cycle5_native15.txt',10449776,32766),(178388992,31,'seven19_double_star_native31.txt',8811845,65518)]:
  if gfilter and g!=gfilter:continue
  d=z/f'g{g}';go(d,g,2);sourcecheck(g,d/'input');setup(d,g,base);f=C/bank;cap=d/'cap';r,w=os.pipe()
  try:
   a=subprocess.Popen([str(atlas),str(d/f'{g}.native-in'),f'/dev/fd/{w}'],pass_fds=(w,),stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True);os.close(w);w=-1
   b=subprocess.run([str(stream),str(g),str(f),str(cap)],stdin=r,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,check=True);os.close(r);r=-1;u,v=a.communicate();assert a.returncode==0;print(u+v+b.stdout+b.stderr,end='',flush=True);assert f'single pass physical {sz} rows, all {nf} original prices'in b.stderr
  finally:
   if w>=0:os.close(w)
   if r>=0:os.close(r)
  res=d/'after-native';o=cm([ver,d/'input','@'+str(cap),f,res]);assert f'actual double masks {nmask}'in o and ('min strict integer gap 39'in o if g==57671680 else'min strict integer gap 49'in o)
  if g==57671680:
   assert check(d/'input',res,12,False)[0]==[]
  else:
   f=C/'seven19_double_star_high33.txt';lc=d/'layer-caps';lr=d/'layer-left';layer(base,f,lc);cm([ver,d/'input','@'+str(lc),f,lr])
   assert join(d/'input',lr,res,d/'intersection',12)==[(4232,12,8)];q=d/'last';q.write_text('4232\n');o=cm([csp,d,q,'--csp']);assert '40015 full propagation nodes' in o and 'leaf selections passing all actual three-cubes 0'in o
   o=cm([csp,d,q,'--csp2']);assert '39950 full propagation nodes' in o and 'leaf selections passing all actual three-cubes 0'in o
  print('PASS independent integral native upper + bundled certificate closes all minimal responding supports >=12 for',g,flush=True)
if __name__=='__main__':
 a=sys.argv[1:];gg=[i for i in a if i.startswith('--graph=')];g=int(gg[0].split('=')[1])if gg else 0
 if gg:a.remove(gg[0])
 run(*a,gfilter=g)
