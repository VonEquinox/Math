"""Cold replay for every six-dimensional true 18-row sevenfold multicover requiring >=6 actual cuts. Native maximal enumeration, actual five-cut Walsh obstruction, then wedge exception; no floating estimates."""
from pathlib import Path
import os,sys,tempfile,subprocess,numpy as np,shutil
P=Path(__file__).resolve().parent;S=P.parent/'astra_cube6/small';env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def main(w):
 w.mkdir(exist_ok=True,parents=True)
 def run(c):
  z=subprocess.run([str(s)for s in c],cwd=w,env=env,text=True,capture_output=True,check=True);print(z.stdout.strip(),flush=True);return z
 def compile(src):
  f=w/src.stem
  if not f.exists()or f.stat().st_mtime<src.stat().st_mtime:
   tmp=w/(src.stem+'-portable-includes.cpp');inc='\n'.join('#include <'+s+'>' for s in 'algorithm array vector map set unordered_map unordered_set iostream fstream numeric cstdint cstdlib cstring cmath stdexcept tuple utility string cassert sstream functional limits queue bitset climits iterator'.split());tmp.write_text(src.read_text().replace('#include <bits/stdc++.h>',inc).replace('#include<bits/stdc++.h>',inc));run([os.environ.get('CXX','c++'),'-O2','-std=c++17',tmp,'-o',f])
  return f
 listfile=compile(S/'enumerate_maximal.cpp');V=[s for s in range(1,128)if s.bit_count()<=3];z=subprocess.run([listfile,'6'],cwd=w,capture_output=True,text=True,check=True);assert 'traces=223559' in z.stderr;classes={}
 for l in z.stdout.splitlines():
  d,*a,_=map(int,l.split());v=tuple(sorted(a+[2*d-sum(a)]));classes[d,v]=sum((10,2,1)[s.bit_count()-1]for s in V if sum(v[i]for i in range(7)if s>>i&1)==d)
 txt=''.join(' '.join(map(str,[d,w0,*v]))+'\n'for(d,v),w0 in sorted(classes.items(),key=lambda z:(-z[1],z[0][0],z[0][1])));assert len(classes)==243 and txt==(S/'classes.txt').read_text();(w/'classes.txt').write_text(txt);run([compile(P.parent/'astra_cube6/small8proof/catalog.cpp')])
 # Previously developed strict maximalized bounds: same source/normalized columns regenerated above.
 for k,pn in [(4,'edge4_orbits'),(5,'edge5_orbits')]:
  spec=w/f'e{k}-typed.in';z=run([compile(S/(pn+'.cpp')),k,spec]);assert f'moment-admissible strata {12 if k==4 else 14}'in z.stdout
  if k==4:
   shutil.copy(S/'edge4_congruences.py',w);z=run([sys.executable,w/'edge4_congruences.py',spec]);assert 'PASS:'in z.stdout
  else:
   out=w/'e5none';z=run([compile(S/'edge5_excess.cpp'),spec,out,5]);assert not out.read_text().strip()and 'labeled spectra 0' in z.stdout
   shutil.copy(S/'five_terminal_independent.py',w);z=run([sys.executable,w/'five_terminal_independent.py']);assert 'PASS independent' in z.stdout
 for p in (3,4,5):
  run([sys.executable,P/'six18_cut_bands.py',p,w/f'wedge{p}.json'])
 import json
 from six18_cut_bands import C,H
 wd=(1,5,10);assert not json.loads((w/'wedge3.json').read_text())
 assert all(not any(tuple(s)==wd for s,n in pr)for e,pr in json.loads((w/'wedge4.json').read_text()))
 pp=[(tuple(e),tuple((tuple(s),n)for s,n in pr))for e,pr in json.loads((w/'wedge5.json').read_text())if any(tuple(s)==wd for s,n in pr)];D=(4,4,12);E=(5,0,10);B=(3,9,12)
 assert pp==[((0,6,9),((wd,1),(B,10),(D,2))),((1,2,7),((wd,1),(E,1),(B,10),(D,1))),((0,7,7),((wd,1),(E,1),(B,11)))]
 run([sys.executable,P/'six18_wedge5.py']);print('PASS all-real at least 6 actual cut sheets',flush=True)
if __name__=='__main__':main(Path(sys.argv[1]).resolve())
