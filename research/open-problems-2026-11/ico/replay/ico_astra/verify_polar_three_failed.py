"""Full exact replay of the three-failed-pentavalent-block theorem. Does not call an optimization solver."""
import os,sys,subprocess,tempfile
from pathlib import Path
here=Path(__file__).resolve().parent
def main():
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def run(cmd,**kw):return subprocess.run(list(map(str,cmd)),cwd=here,env=env,check=True,**kw)
 run(['g++','-std=c++17','-O3','polar_gamma_dd.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_polar_dd'])
 run([sys.executable,'polar_partial_gamma.py']);run([sys.executable,'polar_dd_audit.py'])
 for d in ([],[0,2],[0,4],[0,6]):run([sys.executable,'verify_polar_value_capacity.py',*d,'replay',*(['table'] if d==[0,6]else[])])
 with tempfile.TemporaryDirectory(prefix='ico_polar_charge_')as tmp:
  inp=Path(tmp)/'instance';exe=Path(tmp)/'search';run([sys.executable,'polar_capacity_coverage.py',inp,0,6])
  for f in ('polar_cap_integer.cpp','polar_cap_audit.cpp'):
   run(['g++','-std=c++17','-O3',f,'-o',exe]);out=run([exe],input=inp.read_text(),text=True,capture_output=True).stdout.strip();print(out,flush=True);assert out.startswith('NONE ')
 print('PASS no width-eleven Z factorization with at most two actual pentavalent balance failures, in any ambient dimension.',flush=True)
if __name__=='__main__':main()
