"""One complete, global four-failed-block orbit, not the full tier."""
import sys,os,subprocess,tempfile
from pathlib import Path
from polar_capacity_census import reps
h=Path(__file__).resolve().parent
def main():
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def run(a,**kw):return subprocess.run(list(map(str,a)),cwd=h,env=env,check=True,**kw)
 D=(0,2,8,16);assert dict(reps(4))[D]==30 and sum(dict(reps(4)).values())==495
 run(['g++','-O3','-std=c++17','polar_gamma_dd.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_polar_dd']);run([sys.executable,'verify_polar_value_capacity.py',*D,'replay','table'])
 with tempfile.TemporaryDirectory(prefix='ico_polar4proof_')as t:
  t=Path(t);a=t/'tables';run([sys.executable,'polar_capacity_coverage.py',a,*D])
  for name,expect in [('polar_subfamily_charge',1997),('polar_family_flow',1932)]:
   ex=t/name;run(['g++','-O3','-std=c++17',name+'.cpp','-o',ex]);out=run([ex,0],input=a.read_text(),text=True,capture_output=True).stdout;print(out,end='',flush=True);ls=out.splitlines()[-1];assert ls.startswith('NONE ')and f'branches {expect} 'in ls
 print('PASS all 30 physical four-failure subsets in orbit {0,2,8,16} unavailable in any width-eleven polar nonnegative factorization. Other four-set orbits are not implied.',flush=True)
if __name__=='__main__':main()
