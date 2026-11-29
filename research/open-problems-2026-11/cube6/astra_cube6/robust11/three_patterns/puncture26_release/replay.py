"""Portable proof. Default: two physical positives plus strict upper and all extrapolation blocks; --full: finite geometric input and cold negative/positive independence. No precomputed searches or libraries."""
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copy2
from itertools import product
from collections import Counter
import subprocess,sys,json,hashlib
p=Path(__file__).resolve().parent;j=p/'pair_small_exact';pp=p/'period';zz=p/'robust11/three_patterns/positive_real_spectrum'
def run(*x,**kw):subprocess.run([str(a)for a in x],check=True,**kw)
def py(*a):run(sys.executable,'-B',*a)
def rows(z):
 if 'rows' in z:return z['rows']
 assert all(d==1 for d,c in z['planes']);return [c for d,c in z['planes']]
def verify(k,m,R,st):
 assert len(R)==m and all(len(c)==7 and sum(c)==2 and all(type(x)is int for x in c)for c in R)
 hs=[sum(sum(c[i]for i in range(6)if v>>i&1)==1 for c in R)for v in range(64)]
 assert not hs[0] and (not st or not hs[3])and min(hs[v]for v in range(1,64)if v!=3)>=k
 return hs
manifest=p/'SHA256SUMS'
for row in manifest.read_text().splitlines():
 hh,name=row.split(maxsplit=1);assert hashlib.sha256((p/name).read_bytes()).hexdigest()==hh,name
py(j/'q26_audit/verify_real63.py')
for k,m,f in[(26,64,zz/'strict-k26-m64.json'),(27,66,pp/'k27-m66.json')]:
 z=json.loads(f.read_text());R=rows(z);h=verify(k,m,R,True);assert h==z['hits'];print('PASS strict native',k,m,dict(sorted(Counter(h[s]for s in range(1,64)if s!=3).items())),flush=True)
py(pp/'verify.py',pp/'certificates.json');base=json.loads((pp/'certificates.json').read_text());assert all(k in base['certified_smaller']for k in (24,25)) and base['sufficient_threshold']==28
print('PASS strict at 27 and for all greater; free at every k>=24; lower + strict-26 exclusion gives sharp strict threshold 27.',flush=True)
if '--full' in sys.argv:
 with TemporaryDirectory() as top:
  t=Path(top);(t/'data').mkdir();(t/'proof').mkdir();copy2(p/'geometry/check_real_catalogue.py',t/'proof');run('g++','-O3','-std=c++17',p/'geometry/maximal_real.cpp','-o',t/'max')
  with(t/'data/real_orbits6.tsv').open('w')as o:run(t/'max','6',stdout=o)
  py(t/'proof/check_real_catalogue.py')
 py(j/'replay26_strict.py')
 for case in(37,38):py(j/'repeat26_yes.py',case)
 py(j/'q26_audit/run.py')
 print('PASS all clean recompilations; strict exclusion and free construction/opposite fixing.',flush=True)
