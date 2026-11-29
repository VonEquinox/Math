"""Six actual cuts impossible in any real 6D/18-sheet/7-cover. Cold catalog and maximal orbit walk; optional --reuse-established-six uses the converged 4271 input as a checkpoint, still checks EVERY terminal against native nonnegative excess and true wedges."""
from pathlib import Path
import subprocess,sys,os,shutil,json
P=Path(__file__).resolve().parent;S=P.parent/'astra_cube6/small'
def main(w,quick):
 w=Path(w).resolve();w.mkdir(exist_ok=True,parents=True);env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def run(cmd,cwd=None,fd=None):
  return subprocess.run(list(map(str,cmd)),cwd=cwd or w,env=env,stdout=fd,check=True)
 def compile(src):
  f=w/src.stem
  if not f.exists()or f.stat().st_mtime<src.stat().st_mtime:
   sp=w/(f.stem+'-build.cpp');inc='\n'.join('#include <'+h+'>'for h in 'algorithm array vector map set unordered_map unordered_set iostream fstream numeric cstdint cstdlib cstring cmath stdexcept tuple utility string cassert sstream functional limits queue bitset climits iterator chrono'.split());sp.write_text(src.read_text().replace('#include <bits/stdc++.h>',inc).replace('#include<bits/stdc++.h>',inc));run(['c++','-O2','-std=c++17','--param','ggc-min-expand=15','--param','ggc-min-heapsize=8000',sp,'-o',f])
  return f
 if quick:
  shutil.copy(S/'classes.txt',w/'classes.txt');run([compile(P.parent/'astra_cube6/small8proof/catalog.cpp')]);shutil.copy(S/'e6-typed.in',w/'spec')
 else:
  run([sys.executable,P/'six18_truecut_replay.py',w]);run([compile(S/'edge5_orbits.cpp'),6,'spec']);assert (w/'spec').read_text()==(S/'e6-typed.in').read_text()
 ex=compile(S/'edge5_excess.cpp');assert len((w/'spec').read_text().splitlines())==4271
 with (w/'terminal.log').open('w')as f:run([ex,'spec','high.cert',6],fd=f)
 assert (w/'high.cert').read_text()==''and'TOTAL 4271 strata with exact nonnegative excess 0' in (w/'terminal.log').read_text()
 # independent mathematical entry: exact 63-point low-wedge cells.
 wp=w/'wprofiles.json';run([sys.executable,P/'six18_cut_bands.py',6,wp]);from six18_wedge6 import rows,D0,E0;B=(3,9,12);wd=(1,5,10)
 all0=json.loads(wp.read_text());ret=[]
 for e,sc in all0:
  dic={tuple(s):n for s,n in sc}
  if wd not in dic:continue
  assert dic.pop(wd)==1;dic.pop(B);L=tuple(sorted(s for s,n in dic.items()for _ in range(n)));ret.append((tuple(e),L))
 assert len(all0)==521 and sorted(ret)==sorted((e,tuple(sorted(L)))for e,L in rows)
 ww=w/'wedge';run([sys.executable,P/'six18_wedge6_native.py',ww,w/'nonedge.bin']);assert len((ww/'all.in').read_text().splitlines())==18
 with (ww/'end.log').open('w')as f:run([ex,'all.in','w.result',6],ww,f)
 assert (ww/'w.result').read_text()==''and'TOTAL 18 strata with exact nonnegative excess 0' in(ww/'end.log').read_text()
 # Alternate terminal: regardless of C++ pivot, enumerates all direct pair-star budgets in a different coordinate system.
 script=ww/'independent.py';t=(S/'five_terminal_independent.py').read_text();t=t.replace("'e5-typed.in'","'all.in'").replace('2*z-13+q','2*z-12+q').replace('2*z-(13-q)','2*z-(12-q)').replace("stats['codeg']==5576 and stats['triple']==78","stats['codeg']==54 and stats['triple']==0");script.write_text(t);run([sys.executable,script],ww)
 print('PASS actual six-cube 18/7 has at least seven genuine cuts. Geometric lower bound, not a statement of sharpness.',flush=True)
if __name__=='__main__':main(sys.argv[1],'--reuse-established-six'in sys.argv[2:])
