import subprocess,sys,os,tempfile,json
from pathlib import Path
here=Path(__file__).resolve().parent
def run(cmd,**kw):return subprocess.run(list(map(str,cmd)),cwd=here,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'),check=True,**kw)
def main():
 from polar_capacity_census import reps
 out=dict(reps(3));D={d:(v,a,m)for d,v,a,m in [((0,2,4),60,10642337,1000021),((0,2,8),60,11169284,1010837),((0,2,16),20,11323389,1027165),((0,2,18),60,10983731,1000015),((0,4,12),20,10684242,1000023)]};assert out=={d:v[0]for d,v in D.items()}and sum(out.values())==220
 if '--full'in sys.argv:run([sys.executable,'verify_polar_three_failed.py'])
 run(['g++','-O3','-std=c++17','polar_gamma_dd.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_polar_dd'])
 with tempfile.TemporaryDirectory(prefix='ico_polar_4fail_')as t:
  EX=[]
  for fn in ('polar_subfamily_charge','polar_family_flow'):
   e=Path(t)/fn;EX.append(e);run(['g++','-O3','-std=c++17',fn+'.cpp','-o',e])
  for d,(o,a,m)in D.items():
   nm='_'.join(map(str,d));x=json.loads((here/f'polar_value_exact_{nm}.json').read_text());assert (a,m)==(x['demand'],x['max'])
   soft=a<=11*m;run([sys.executable,'verify_polar_value_capacity.py',*d,'replay',*(['table']if soft else[])])
   if not soft:continue
   assert a>10*m;inp=Path(t)/'case';run([sys.executable,'polar_capacity_coverage.py',inp,*d]);raw=inp.read_text()
   for e in EX:
    s=run([e,0],input=raw,text=True,capture_output=True).stdout;print(s,end='',flush=True);assert s.splitlines()[-1].startswith('NONE ')
 print('PASS every one of 220 three-failed-pentavalent cases; any width-eleven polar factorization must have at least FOUR genuinely nonzero local balance blocks, in any dimension.',flush=True)
if __name__=='__main__':main()
