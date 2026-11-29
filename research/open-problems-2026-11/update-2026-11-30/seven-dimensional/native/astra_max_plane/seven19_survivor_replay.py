"""From primitive candidates, 4D complete raw Boolean traces and sparse integer price certificates. No numerical optimizer; graph-conditioned geometry and native 4D mask/6D,5D true-cut checking by independent source equations and hit counts."""
from pathlib import Path
import subprocess,sys,os,json,numpy as np
from seven19_triple_loss_input import run as geometry_input
P=Path(__file__).resolve().parent
def verify(dr,tys='PY',tags=('T14',),reuse=None):
 dr=Path(dr).resolve();dr.mkdir(exist_ok=True,parents=True);env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def run(a):subprocess.run(list(map(str,a)),cwd=dr,env=env,check=True)
 def comp(name,src):
  ex=dr/name;run(['c++','-std=c++17','-O3',P/src,'-o',ex]);return ex
 from four15_real_templates import F
 tr=dr/'all-traces4';tr.write_text(''.join(str(h>>1)+'\n'for h in F if h))
 if reuse is None:
  from seven19_five_graph_replay import run as common
  common(dr,[]);tab=dr/'walsh-q';sp=dr/'p5spectra';cat=dr/'c4';run([sys.executable,P/'four16_highcut_catalog.py',cat]);cat=cat/'catalog';arc=comp('orient','seven19_fourteen_geometry.cpp')
 else:
  w=Path(reuse);tab=w.parent/'base/walsh-q';sp=w.parent/'p5';cat=w.parent/'fourhi/catalog'
 raw=comp('four-enumerate','four16_all_models.cpp');ex=comp('survivor-cold','seven19_survivor_verify.cpp')
 for ty in tys:
  if reuse is None:
   si=dr/f'canonical-{ty}';geometry_input(ty,tab,sp,si);atlas=dr/f'{ty}.atlas';run([arc,si,atlas])
  else:atlas=w/f'{ty}16.bin'
  for tag in tags:
   c=int(tag[1:]);f=dr/f'{tag}-raw';run([raw,tr,cat,f,c]);q=dr/f'{tag}.npy';run([sys.executable,P/'seven19_folds_fulltemplates.py',f,q,c]);L=np.load(q).astype('<u2');assert L.shape==(3079 if c==14 else 171543 if c==13 else L.shape[0],14);arr=dr/f'{tag}.u16';cert=json.loads((P/f'certificate_examples/seven19_survivor_{ty}_{tag}.json').read_text());extra=[]
   if isinstance(cert,dict):
    yc=cert['prices'];sf=dr/f'{ty}{tag}.scope';assert len(yc)==len(cert['scopes']);sf.write_text(''.join(str(len(g))+' '+' '.join(map(str,g))+'\n'for g in cert['scopes']));extra=[sf]
   else:yc=cert
   if tag=='T13':
    from seven19_survivor_tail import check
    tail=json.loads((P/f'certificate_examples/seven19_survivor_{ty}_T13_tail.json').read_text());stage=dr/'joint'/ 'run';stage.mkdir(parents=True,exist_ok=True);(stage.parent/'base').mkdir(exist_ok=True)
    for a,b in [(tab,stage.parent/'base'/'walsh-q'),(sp,stage.parent/'p5'),(atlas,stage/f'{ty}16.bin'),(q,stage/'T13.npy')]:
     if not b.exists():b.symlink_to(a.resolve())
    check(ty,stage,tail);L=np.delete(L,sorted(map(int,tail['templates'])),axis=0)
   L.tofile(arr);Y=np.zeros((len(yc),142),dtype=np.int64)
   for j,r in enumerate(yc):
    for i,v in r:assert Y[j,i]==0 and v>0;Y[j,i]=v
   pf=dr/f'{ty}{tag}.y';pf.write_text(str(len(yc))+'\n'+'\n'.join(' '.join(map(str,r))for r in Y)+'\n');run([ex,ty,arr,pf,atlas,len(L),*extra])
  if reuse is None:atlas.unlink() # The validated atlas is purely an intermediate; bounded scratch during a multi-graph replay.
if __name__=='__main__':verify(sys.argv[1],sys.argv[2]if len(sys.argv)>2 else'PY',sys.argv[3].split(',')if len(sys.argv)>3 else['T14'],sys.argv[4]if len(sys.argv)>4 else None)
