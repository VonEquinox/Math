"""Fresh audit: a maximized 25-plane ten-cover must have at least nine cuts.
No previous proof logs or LP. --work requires an empty directory."""
import argparse,os,subprocess,tempfile,sys,shutil
from pathlib import Path
Q=Path(__file__).resolve().parent.parent;S=Q/'small';env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def call(w,*args,log=None):
 z=subprocess.run(list(map(str,args)),cwd=w,env=env,text=True,capture_output=True,check=True)
 if log:(w/log).write_text(z.stdout)
 return z
def run(w):
 assert not list(w.iterdir())
 for name,p in [('enumerate_maximal',S),('catalog',Q/'small8proof'),('ten_sparse',S),('ten_excess',S)]:call(w,'c++','-O3','-std=c++17',p/(name+'.cpp'),'-o',w/name)
 p=call(w,w/'enumerate_maximal',6);assert 'traces=223559'in p.stderr
 V=[v for v in range(1,128)if v.bit_count()<=3];classes={}
 for line in p.stdout.splitlines():
  rhs,*a,old=map(int,line.split());a=tuple(sorted(a+[2*rhs-sum(a)]));classes[rhs,a]=sum((10,2,1)[v.bit_count()-1]for v in V if sum(a[i]for i in range(7)if v>>i&1)==rhs)
 assert len(classes)==243;(w/'classes.txt').write_text(''.join(' '.join(map(str,[d,wt,*a]))+'\n' for(d,a),wt in sorted(classes.items(),key=lambda z:(-z[1],z[0][0],z[0][1]))));p=call(w,w/'catalog');print(p.stdout.strip(),flush=True)
 assert 32*3+24*(25-3)<10*63
 for e,n in [(4,0),(5,0),(6,0),(7,0),(8,106)]:
  p=call(w,w/'ten_sparse',e,'strata',log=f'spec-{e}.log');assert f'moment-admissible strata {n} subgroup' in p.stdout;print([z for z in p.stdout.splitlines()if 'label-fixed'in z][0],flush=True)
  p=call(w,w/'ten_excess','strata','explicit',e,log=f'lower-{e}.log');assert 'labeled spectra 0' in p.stdout and not (w/'explicit').read_text()
 shutil.copy(S/'sparse_terminal_reference.py',w/'reference.py');p=call(w,sys.executable,'reference.py','strata',10,17,log='ref8.log');assert 'PASS independent' in p.stdout;print(p.stdout.strip());print('PASS: f(6,10)=25 implies at least NINE true cuts. No claim for nine or more cuts.')
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--work',type=Path);a=ap.parse_args()
 if a.work:q=a.work.resolve();q.mkdir(exist_ok=True,parents=True);run(q)
 else:
  with tempfile.TemporaryDirectory()as t:run(Path(t))
