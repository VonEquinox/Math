"""Standalone, from-empty proof: 18/7 requires at least five cuts.
No high-level optimizer, previous certificates, cached geometry, or incomplete root.
Only NumPy 2 for integer popcount and C++17; --first-only audits alternate
weaker symmetry (first atom only) in addition to the default full tree."""
from pathlib import Path
import itertools,tempfile,subprocess,sys,shutil,os,argparse
P=Path(__file__).resolve().parent.parent;S=P/'small';env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(w,cmd,quiet=False):
 z=subprocess.run(list(map(str,cmd)),cwd=w,env=env,capture_output=True,text=True,check=True)
 if not quiet:print(z.stdout.strip(),flush=True)
 return z
def go(w,ext):
 assert not list(w.iterdir());V=[x for x in range(1,128) if x.bit_count()<=3]
 for q,pa in [('enumerate_maximal',S),('catalog',P/'small8proof'),('edge4_orbits',S),('edge4_excess',S)]+([('edge4_onesym',S)] if ext else []):
  run(w,['c++','-O3','-std=c++17',pa/(q+'.cpp'),'-o',w/q],True)
 for q in ['edge3_independent.py','edge4_congruences.py']:shutil.copy(S/q,w/q)
 c=run(w,[w/'enumerate_maximal',6],True);assert 'traces=223559'in c.stderr;classes={}
 for l in c.stdout.splitlines():
  d,*a,old=map(int,l.split());a=tuple(sorted(a+[2*d-sum(a)]));classes[d,a]=sum((10,2,1)[v.bit_count()-1] for v in V if sum(a[i] for i in range(7) if v>>i&1)==d)
 assert len(classes)==243;(w/'classes.txt').write_text(''.join(' '.join(map(str,[d,wt,*a]))+'\n' for (d,a),wt in sorted(classes.items(),key=lambda z:(-z[1],z[0][0],z[0][1]))));run(w,[w/'catalog'])
 s=run(w,[sys.executable,'edge3_independent.py']);assert 'e 3 all 1034881'in s.stdout and 'e 2 all 155'in s.stdout
 s=run(w,[w/'edge4_orbits',4,'e4-orb.in']);assert 'moment-admissible strata 12' in s.stdout
 s=run(w,[sys.executable,'edge4_congruences.py']);assert 'PASS:'in s.stdout
 s=run(w,[w/'edge4_excess','e4-orb.in','none.in']);assert 'labeled spectra 0' in s.stdout and not(w/'none.in').read_text()
 if ext:
  s=run(w,[w/'edge4_onesym',4,'one.in']);assert 'moment-admissible strata 90' in s.stdout
  s=run(w,[sys.executable,'edge4_congruences.py','one.in']);assert 'PASS:'in s.stdout
 print('PASS fresh: at least FIVE true cuts necessary for a real maximal 18-plane 7-cover of the six-cube. No 5+ branch is classified here.',flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--work',type=Path);ap.add_argument('--first-only',action='store_true');ar=ap.parse_args()
 if ar.work:w=ar.work.resolve();w.mkdir(parents=True,exist_ok=True);go(w,ar.first_only)
 else:
  with tempfile.TemporaryDirectory() as t:go(Path(t),ar.first_only)
