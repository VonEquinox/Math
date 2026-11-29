"""Cold replay of the seven-dimensional path obstruction; physical normalized native directions may be reused as an optional speed-up. Default regenerates them from original 7D Cramer catalogue and 6,414 admissible frequency profiles. Does not use any discovery LP or intermediate results. Large temporary atlas kept only once. Upper bound 12 on the 4D quotient is a previously proved input; its standalone cold checker is explicitly linked in the proof."""
from pathlib import Path
import numpy as np,subprocess,sys,os
from seven19_backbone_input_cold import prepare
P=Path(__file__).resolve().parent;C=P/'certificate_examples';cent=[292,378,379,693,698,699,726,774,791,792]
def run(dr,reuse=None):
 r=Path(dr).resolve();r.mkdir(parents=True,exist_ok=True);env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def cm(args,log=None):
  q=subprocess.run(list(map(str,args)),cwd=r,env=env,text=True,stdout=subprocess.PIPE,check=True);print(q.stdout,end='',flush=True)
  if log:(r/log).write_text(q.stdout)
  return q.stdout
 def exe(name,src):
  x=r/name;cm(['c++','-O3','-std=c++17',P/src,'-o',x]);return x
 if reuse is None:
  from seven19_five_graph_replay import run as original
  from seven19_triple_loss_input import run as setup
  original(r,[]);tab=r/'walsh-q';sp=r/'p5spectra';oi=r/'orient.in';setup('P',tab,sp,oi);atlas=r/'P.atlas';cm([exe('orient','seven19_fourteen_geometry.cpp'),oi,atlas])
 else:atlas=Path(reuse).resolve()
 c4=r/'four-catalog';cm([sys.executable,P/'four16_highcut_catalog.py',c4]);cat=c4/'catalog';model=r/'internal';model.mkdir(exist_ok=True);assert not list(model.glob('live*.npy'))
 first=exe('native','seven19_matching_verify.cpp');raw=cm([first,atlas,C/'seven19_P6_backbone164.txt'],'first.log');assert 'minimum integer separation 64'in raw and 'uncovered canonical centers '+' '.join(map(str,cent))in raw
 prepare('P',atlas,cat,model,12);out=cm([exe('three-local','seven19_backbone_local.cpp'),model,*cent],'three.log');assert out.count('counted 942841')==10 and sum(len(np.fromfile(model/f'local{j}.i32','<i4'))for j in cent)==19009
 cm([sys.executable,P/'seven19_fourfold_local.py',model]);out=cm([exe('four-local','seven19_fourfold_local.cpp'),model,'local',*cent],'four.log');expected=[10,0,2,0,2,6,0,3,6,1];Q=[]
 for j,n in zip(cent,expected):
  ls=np.fromfile(model/f'local4raw_{j}.i32',dtype='<i4');assert len(ls)==n;Q.extend((j,int(i)//971,int(i)%971)for i in ls)
 ep=r/'all-endpoints';ep.write_text(''.join('%d %d %d\n'%q for q in sorted(Q)));assert ep.read_bytes()==(C/'seven19_P6_terminal30.txt').read_bytes();cm([exe('independent-four','seven19_fourfold_independent.cpp'),model,*cent],'independent-four.log');out=cm([first,atlas,C/'seven19_P6_terminal25.txt',ep],'terminal.log');assert '30 of 30'in out and 'gap 1834'in out
 print('PASS: with P6 plus two isolated augmented labels as its entire true-cut graph, a seven-dimensional 19-plane 7-cover is impossible.',flush=True)
if __name__=='__main__':run(*sys.argv[1:])
