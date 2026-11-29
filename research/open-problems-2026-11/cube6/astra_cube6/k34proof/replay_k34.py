"""Pure integer K3,4 exclusion on all 223,559 true maximal cube traces.
Requires C++17, numpy, scipy (floating LP used ONLY to propose a few small
nonnegative region-price vectors, each verified on all 3356 column orbits)."""
from pathlib import Path
import tempfile,subprocess,shutil,sys,os,itertools,collections
P=Path(__file__).resolve().parent.parent;S=P/'small';ENV=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(w,cmd,data=False):
 z=subprocess.run(list(map(str,cmd)),cwd=w,env=ENV,capture_output=True,text=True,check=True)
 if not data:print(z.stdout.strip(),flush=True)
 return z
def go(w):
 assert not list(w.iterdir())
 for q,p in [('enumerate_maximal',S),('catalog',P/'small8proof'),('orbit_histogram',S),('orbit_native',S)]:run(w,['c++','-O3','-std=c++17',p/(q+'.cpp'),'-o',w/q])
 for q in ['graph_orbit_catalog_full.py','region_raw_prices.py','orbit_anchor.py']:shutil.copy(S/q,w/q)
 V=[x for x in range(1,128) if x.bit_count()<=3];E=list(itertools.combinations(range(7),2));c=run(w,[w/'enumerate_maximal',6],True);assert 'traces=223559'in c.stderr;classes={}
 for l in c.stdout.splitlines():
  d,*a,old=map(int,l.split());a=tuple(sorted(a+[2*d-sum(a)]));classes[d,a]=sum((10,2,1)[v.bit_count()-1] for v in V if sum(a[i] for i in range(7) if v>>i&1)==d)
 assert len(classes)==243;(w/'classes.txt').write_text(''.join(' '.join(map(str,[d,wt,*a]))+'\n' for (d,a),wt in sorted(classes.items(),key=lambda z:(-z[1],z[0][0],z[0][1]))));run(w,[w/'catalog'])
 G=32700;e=[(a,b) for i,(a,b) in enumerate(E) if G>>i&1];u=set(i for i in range(7) if sum(i in x for x in e)==4);assert len(u)==3 and all((a in u)!=(b in u) for a,b in e) and len(e)==12
 d=[max(0,7-sum((v>>a^v>>b)&1 for a,b in e)) for v in V];(w/'six7.graphs').write_text(' '.join(map(str,[0,G,12,35,223538,*d]))+'\n')
 run(w,[sys.executable,'graph_orbit_catalog_full.py',0,'full.txt']);run(w,[sys.executable,'region_raw_prices.py','full.txt','red.txt'])
 # maxbad=6 is vacuous: six unclassified noncut residual slots, all real faces allowed.
 import numpy as np
 H=np.fromfile(w/'nonedge.bin','<u8');js=[0,1,3,7,12,22];need=[sum((int(H[j])>>i)&1 for j in js) for i in range(63)];(w/'control.graphs').write_text(' '.join(map(str,[0,G,12,35,223538,*need]))+'\n');(w/'control.in').write_text(' '.join(map(str,[0,0,1,0,6,len(js),*js]))+'\n');ctrl=subprocess.run([w/'orbit_native','control','control.in'],cwd=w,capture_output=True,text=True);assert ctrl.returncode==1 and ctrl.stdout.startswith('YES');ids=list(map(int,ctrl.stdout.split('ids')[1].split()));assert len(ids)==6 and all(sum((int(H[j])>>i)&1 for j in ids)>=need[i] for i in range(63));print('native solver synthetic real six-slot positive explicitly reverified on all 63 entries',flush=True)
 run(w,[w/'orbit_histogram','red.txt','census.in',6]);run(w,[sys.executable,'orbit_anchor.py','census.in','tag.in',0,0]);z=run(w,[w/'orbit_native','six7','tag.in']);assert 'ALL 3983 original 63-point domains rigorously empty' in z.stdout;print('PASS: exactly K3,4 as the simple cut graph is impossible; arbitrary genuine noncut exceptions allowed.',flush=True)
if __name__=='__main__':
 if len(sys.argv)>1:
  w=Path(sys.argv[1]).resolve();w.mkdir(parents=True,exist_ok=True);go(w)
 else:
  with tempfile.TemporaryDirectory() as t:go(Path(t))
