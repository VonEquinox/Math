from verify_polar_rankone_six import h,run
from pathlib import Path
import os,sys,subprocess,json
def main():
 run(['g++','-O3','-std=c++17','polar_gamma_dd.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_polar_dd']);run(['g++','-O3','-std=c++17','polar_bipolar_pack.cpp','-o','/tmp/ico_polar_bipack']);run(['g++','-O3','-std=c++17','polar_bipolar_skip.cpp','-o','/tmp/ico_polar_biskip']);run([sys.executable,'polar_balanced_equivariant_lines.py',5,3]);env0=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 for tag in ['skip','pack']:
  o=subprocess.run([sys.executable,'polar_bipolar_equivariant_audit.py','5','3','14','3'],cwd=h,check=True,env=dict(env0,ICO_BIPMODE=tag),text=True,capture_output=True).stdout;last=o.splitlines()[-1];print(tag,last,flush=True);assert last=="FINAL 5 3 14 23 representatives {'NONE': 781}"
 run([sys.executable,'polar_balanced_tripartition_control.py']);run([sys.executable,'verify_polar_balanced15_factor.py']);print('PASS exact constrained optimum is FIFTEEN: width14 ruled out by two independent signed-cluster enumerations over all 781 safe modular directions; width15 attained by ten explicitly published-here 30x15 / 15x32 exact nonnegative balanced factors of ordinary height rank five. This is not unrestricted xc(P).',flush=True)
if __name__=='__main__':main()
