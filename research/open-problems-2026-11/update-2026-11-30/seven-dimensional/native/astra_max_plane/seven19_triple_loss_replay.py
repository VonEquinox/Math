"""Cold replay: optionally pass already independently audited primitive Fourier-support tables; by default creates them from Cramer catalogue. No LP solver or saved orientation enumeration."""
import sys,json,subprocess,os
from pathlib import Path
import numpy as np
from seven19_triple_loss_lift import templates
from seven19_layers import signatures
P=Path(__file__).resolve().parent
def run(dr,kk,tab=None,spec=None):
 dr=Path(dr).resolve();dr.mkdir(exist_ok=True,parents=True);env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def run(a):subprocess.run(list(map(str,a)),cwd=dr,check=True,env=env)
 if tab is None:
  from seven19_five_graph_replay import run as baseline
  baseline(dr,[]);tab=dr/'walsh-q';spec=dr/'p5spectra'
 T=[tuple(map(int,l.split()[:4]))for l in Path(tab).read_text().splitlines()];lines=Path(spec).read_text().splitlines();assert len(lines)==6414;used=sorted({int(q.split(':')[0])for l in lines for q in l.split('|')[1].split()});H=signatures();a=sorted(r for i in used for r in H[T[i]]);assert len(a)==1490==len(set(a));fs=dr/'normal';fs.write_text(str(len(a))+'\n'+'\n'.join(' '.join(map(str,r))for r in a)+'\n')
 U=templates();ts=dr/'templates';ts.write_text(str(len(U))+'\n'+'\n'.join(' '.join(map(str,r))for r in U)+'\n');exe=dr/'fresh-replay';run(['c++','-O3','-std=c++17',P/'seven19_triple_loss_replay.cpp','-o',exe])
 for g in kk:
  js=P/f'certificate_examples/seven19_triple_loss_{g}.json';rank=P/f'certificate_examples/seven19_triple_loss_{g}_rank.json';rank6=P/f'certificate_examples/seven19_triple_loss_{g}_rank6.json';external=rank6.exists();use=(rank.exists()or external) and not js.exists();js=(rank6 if external else rank)if use else js;cert=json.loads(js.read_text());ys=[[0]*132 for s in cert]
  for y,s in zip(ys,cert):
   for i,z in s:assert y[i]==0 and z>0;y[i]=z
  pf=dr/f'prices-{g}';pf.write_text(str(len(ys))+'\n'+'\n'.join(' '.join(map(str,r))for r in ys)+'\n');cpp=[exe,fs,ts,pf,g]
  if not use:run(cpp);continue
  rhs=dr/f'{g}-targets';run(cpp+[rhs]);R=np.loadtxt(rhs,dtype=np.int64);assert R.shape==(len(ys),181)
  from seven19_triple_loss_input import run as geom
  gi=dr/f'{g}-geometry';geom(g,tab,spec,gi)
  rq=dr/f'{g}-rank-prices';rq.write_text(str(len(ys))+'\n'+'\n'.join(str(int(a))+' '+' '.join(map(str,y))for a,y in zip(R[:,0],ys))+'\n')
  rp=dr/'rankfibers';run(['c++','-O3','-std=c++17',P/'seven19_triple_loss_rankfiber.cpp','-o',rp]);out=dr/f'{g}-fibers';run([rp,gi,rq,out]);Z=np.loadtxt(out,dtype=np.int64);assert Z.shape==(len(ys),127) and np.all(Z>=R[:,0:1])
  if external:
   from seven19_triple_loss_singletonfiber import build,scan
   hh,bb,gg=build();S=np.array([np.minimum(Z[j,63],scan(hh,bb,gg,np.array(y,dtype=np.int64),int(R[j,0])))for j,y in enumerate(ys)]);Z=np.c_[Z[:,:63],Z[:,64:],S]
  margin=(R[:,1:,None]-Z[:,None,:]).max(axis=0);assert np.all(margin>0);print('PASS 180 full-rank templates ×127 possible vanisher rank fibers, exact integer role max / incidence and two different cost charts, minimum strict margin',int(margin.min()),flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],*sys.argv[3:])
