"""Source-only reproduction of the complete lower searches k=4,m=10 and k=9,m=22; generated archives hold no prebaked case index. Run in the research bundle alongside early_pair_threshold and the free4/free9 source folders."""
from tempfile import TemporaryDirectory
from pathlib import Path
from shutil import copytree,copy2
from collections import Counter
import sys,subprocess,json
p=Path(__file__).resolve().parent;r=p.parent;core=r/'early_pair_threshold/core';geom=r/'early_pair_threshold/geometry'
def run(*v,**kw):return subprocess.run([str(x) for x in v],check=True,**kw)
with TemporaryDirectory()as top:
 d=Path(top);o=d/'pair_small_exact';copytree(core,o);(o/'bin').mkdir()
 for f in('high','low'):run('g++','-std=c++17','-O3',o/'src'/(f+'.cpp'),'-o',o/'bin'/f)
 run('g++','-std=c++17','-O3',geom/'maximal_real.cpp','-o',d/'max');(d/'data').mkdir();(d/'proof').mkdir();copy2(geom/'check_real_catalogue.py',d/'proof')
 g=d/'data/real_orbits6.tsv'
 with g.open('w')as f:run(d/'max',6,stdout=f)
 run(sys.executable,'-B',d/'proof/check_real_catalogue.py')
 for k,m in[(4,10),(9,22)]:
  t=d/'robust11/three_patterns'/f'free{k}_exact';t.mkdir(parents=True)
  for f in('catalogue.py','run.py'):copy2(r/f'free{k}_exact'/f,t/f)
  run(sys.executable,'-B',t/'catalogue.py',g)
  for phase in (0,1):run(sys.executable,'-B',t/'run.py',phase,0,10,0)
  run(sys.executable,'-B',p/'audit_one.py',t/f'k{k}m{m}',k,m,g)
  f=r/'positive_real_spectrum'/f'free-k{k}-m{m+1}.json';z=json.loads(f.read_text());R=z['planes'];assert len(R)==m+1;h=[sum(sum(c[i]for i in range(6)if s>>i&1)==d for d,c in R)for s in range(64)];assert h==z['hits']and h[0]==0 and min(h[s]for s in range(1,64)if s!=3)==k;print('PASS native upper k=',k,'m=',m+1,'q=',h[3],'hist',dict(sorted(Counter(h[s]for s in range(1,64)if s!=3).items())),flush=True)
print('PASS free small optima: G(4)=11 and G(9)=23.')
