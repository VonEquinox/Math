"""Recompute the 7D four-cut forest certificates with integer prices and exhaustive splits only. Reads precomputed prices, not a floating LP. For perfect matching a shorter true-six-fold counting corollary needs no tree. The six-dim actual-cut lemma is separate."""
from pathlib import Path
import os,subprocess,sys,numpy as np,json
P=Path(__file__).resolve().parent;S=P.parent/'astra_cube6/small';CE=P/'certificate_examples'
def work(w,graphs):
 w=Path(w).resolve();w.mkdir(exist_ok=True,parents=True);env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',SEVEN_SIX_TRUE_CUTS='7')
 def run(q,fd=None):return subprocess.run(list(map(str,q)),cwd=w,env=env,stdout=fd,check=True)
 def compile(q,src):
  ex=w/q
  if not ex.exists()or not ex.stat().st_size or src.stat().st_mtime>ex.stat().st_mtime:
   sp=w/(q+'-build.cpp');inc='\n'.join('#include <'+h+'>'for h in 'algorithm array vector map set unordered_map unordered_set iostream fstream numeric cstdint cstdlib cstring cmath stdexcept tuple utility string cassert sstream functional limits queue bitset climits iterator chrono'.split());sp.write_text(src.read_text().replace('#include <bits/stdc++.h>',inc).replace('#include<bits/stdc++.h>',inc));run(['c++','-O2','-std=c++17','--param','ggc-min-expand=15','--param','ggc-min-heapsize=8000',sp,'-o',ex])
  return ex
 cf=P/'seven_augmented_orbits.tsv';run([compile('cramer',P/'seven19_cramer_catalog.cpp'),cf]);charge=w/'sixcharge';env['SEVEN_CHARGE_PATH']=str(charge)
 if not charge.exists():
  with charge.open('w')as f:run([compile('chargeexe',P/'seven_projected_charge.cpp'),cf,S/'classes.txt'],f)
 tbl=w/'walsh-q';pr=w/'spectra';run([sys.executable,P/'seven19_walsh_tables.py',tbl])
 with pr.open('w')as f:run([compile('walsh',P/'seven19_walsh_fast.cpp'),4,tbl],f)
 assert len(pr.read_text().splitlines())==850
 gs=graphs or [44171264,184557568,201335296,206569472,218112000,219152384,220200960]
 for g in gs:
  dest=w/f'g{g}.json';cert=CE/('seven19_four_star_prices.json.gz'if g==220200960 else f'seven19_g{g}_strong7_prices.json.gz')
  assert cert.exists(),('no complete certificate registered',g)
  run([sys.executable,P/'seven19_graph4_collect.py',g,tbl,pr,dest]);run([sys.executable,P/'seven19_orbit_proof.py',dest,cert]);print('PASS',g,flush=True)
if __name__=='__main__':work(sys.argv[1],list(map(int,sys.argv[2:])))
