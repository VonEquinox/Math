"""Independent batched orchestration for the exact k=4 and k=9 exceptional lower bounds.
No cached shape, geometry, native assignments or .done records. Both executable products run only once per k.
The second outer audit still enumerates all seven uneliminated row counts."""
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copy2
from hashlib import sha256
import sys,subprocess,json,os
p=Path(__file__).resolve().parent;r=p.parent;core=r/'early_pair_threshold/core';geo=r/'early_pair_threshold/geometry'
def run(*v,**kw):return subprocess.run([str(x)for x in v],check=True,**kw)
def py(*v):return run(sys.executable,'-B',*v)
with TemporaryDirectory()as tmp:
 t=Path(tmp);(t/'data').mkdir();(t/'proof').mkdir();geom=t/'data/real_orbits6.tsv'
 for code,exe in [(geo/'maximal_real.cpp',t/'geometry')]+[(core/'src'/(nm+'.cpp'),t/nm)for nm in('high','low')]:run('g++','-O3','-std=c++17',code,'-o',exe)
 with geom.open('w')as f:run(t/'geometry',6,stdout=f)
 copy2(geo/'check_real_catalogue.py',t/'proof');py(t/'proof/check_real_catalogue.py')
 for k,m in((4,10),(9,22)):
  w=t/f'run{k}';w.mkdir();copy2(r/f'free{k}_exact/catalogue.py',w);py(w/'catalogue.py',geom);X=w/f'k{k}m{m}';J=json.loads((X/'all.json').read_text());up=w/'all-up';lo=w/'all-low';env={**os.environ,'TARGET_K':str(k),'TARGET_M':str(m)}
  # Reverse source order deliberately; case keys remain intrinsic.
  I=list(range(len(J)-1,-1,-1));up.write_text(''.join(f'{X/J[i][0]} '+' '.join(map(str,J[i][1:6]))+f' {w}/h{i}\n'for i in I))
  lo.write_text(''.join(f'{X/J[i][0]} {w}/h{i} {w}/l{i}\n'for i in I))
  run(t/'high',up,env=env,stdout=subprocess.DEVNULL);run(t/'low',lo,env=env,stdout=subprocess.DEVNULL)
  for i,(f,a,b,c,e,P,T,h,g,F,loss,mark)in enumerate(J):
   hdr=list(map(int,(w/f'h{i}').open().readline().split()));low=(w/f'l{i}').read_text();lines=low.splitlines();assert len(hdr)==7 and len(lines)==hdr[-1]+1 and lines[-1].startswith(f'COMPLETE {h} range 0 {hdr[-1]} labels {hdr[-2]}')and lines[-1].endswith('native systems zero')
   (X/f'{i}.done').write_text(json.dumps([i,f,F,mark,loss,hdr,lines[-1],sha256(low.encode()).hexdigest()]))
  py(p/'audit_one.py',X,k,m,geom)
print('PASS batched lower replay from empty temp: all 217 + 147 real cases, no solutions.')
