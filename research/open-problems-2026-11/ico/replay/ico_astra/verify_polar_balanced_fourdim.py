"""Two independent exact 4D rank<=5 b=13 endpoint searches; full optional second finite-field direction catalogue. This proves a common kernel LINE in total polar residual rank two contains at most FOUR true slots."""
from verify_polar_rankone_six import run,h
from pathlib import Path
import subprocess,sys,os,tempfile,json
def main():
 run(['g++','-O3','-std=c++17','polar_gamma_dd.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_polar_dd'])
 for name,exe in [('polar_bipolar_pack','/tmp/ico_polar_bipack'),('polar_bipolar_skip','/tmp/ico_polar_biskip')]:run(['g++','-O3','-std=c++17',name+'.cpp','-o',exe])
 env=dict(os.environ,ICO_ONLY_SLOPES='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 for p,ph in ([(5,3),(11,4)]if '--full'in sys.argv else[(5,3)]):
  subprocess.run([sys.executable,'polar_balanced_line_sieve.py',str(p),str(ph)],cwd=h,check=True,env=env);digits=(p**5-1)//(p-1)
  for method in ['pack','skip']:
   out=run([sys.executable,'polar_bipolar_'+method+'_audit.py',p,ph,13],capture_output=True,text=True).stdout;print(out.splitlines()[-1],flush=True);X=json.loads((h/f'polar_bi{method}_p{p}r{ph}_b13.json').read_text());assert sum(r[2]for r in X)==digits and all(r[-1].startswith('NONE ')for r in X)
  print('PASS ordered-field face restrictions + two independent polarized coverage enumerations for every',digits,'safe projective direction, modulus',p,flush=True)
 print('PASS any balanced width-13 polar factorization with ordinary left rank at most five is impossible. A balanced four-dimensional section outer has at least FOURTEEN vertices. In any six-dimensional eleven-vertex outer of total residual rank exactly two, the common quotient kernel line contains at most FOUR source vertices.',flush=True)
if __name__=='__main__':main()
