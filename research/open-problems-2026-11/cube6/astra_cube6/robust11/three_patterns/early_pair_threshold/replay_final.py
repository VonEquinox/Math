"""Everything required for both optimal eventual cutoff positions. Quick by default; --full rebuilds the real geometric catalogue and verifies the independent early lower bounds."""
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copytree,copy2
import hashlib,subprocess,sys,json
p=Path(__file__).resolve().parent
def run(*v,**kw):return subprocess.run([str(x)for x in v],check=True,**kw)
def py(*v):run(sys.executable,'-B',*v)
for s in(p/'SHA256SUMS').read_text().splitlines():
 h,n=s.split(maxsplit=1);assert hashlib.sha256((p/n).read_bytes()).hexdigest()==h
py(p/'verify_early.py');py(p/'verify16_two_ways.py');py(p/'residue/verify_pair_small_remainders.py')
for k,m in[(14,35),(26,64)]:
 z=json.loads((p/f'strict-k{k}-m{m}.json').read_text());R=z['planes'];assert len(R)==m and all(len(c)==7 and sum(c)==2*d for d,c in R)
 y=[sum(sum(c[i]for i in range(6)if s>>i&1)==d for d,c in R)for s in range(64)];assert y[0]==y[3]==0 and min(y[s]for s in range(1,64)if s!=3)==k
 print('PASS separate strict upper',k,m,flush=True)
if '--full' in sys.argv:
 with TemporaryDirectory()as tmp:
  t=Path(tmp);(t/'data').mkdir();(t/'proof').mkdir();copy2(p/'geometry/check_real_catalogue.py',t/'proof')
  run('g++','-O3','-std=c++17',p/'geometry/maximal_real.cpp','-o',t/'max')
  with(t/'data/real_orbits6.tsv').open('w')as f:run(t/'max',6,stdout=f)
  py(t/'proof/check_real_catalogue.py')
  w=t/'core';copytree(p/'core',w);(w/'bin').mkdir()
  for f in('high','low','alt_high'):run('g++','-O3','-std=c++17',w/'src'/(f+'.cpp'),'-o',w/'bin'/f)
  for f in('reduce.py','run.py','audit_low_budget.py','alternate_high.py','positive.py'):py(w/f,14,34)
 py(p/'strict26/replay.py');py(p/'recover16.py')
 print('PASS sharp free threshold 15 and strict threshold 27; both last-failing integer multiplicities completely replayed.')
