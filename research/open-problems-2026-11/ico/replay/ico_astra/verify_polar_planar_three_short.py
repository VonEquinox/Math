"""Exact replay of the five-dimensional polar exactly-three-short tier. Prerequisite global >=3 genuinely failed blocks has its own independent one-command replay."""
from pathlib import Path
import os,sys,subprocess
here=Path(__file__).resolve().parent
def main():
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def run(c,**kw):return subprocess.run(list(map(str,c)),env=env,cwd=here,check=True,**kw)
 run(['g++','-O3','-std=c++17','polar_gamma_dd.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_polar_dd'])
 for D in ([0,2,16],[0,2,4,-1]):run([sys.executable,'verify_polar_value_capacity.py',*D,'replay'])
 for s in (['polar_grid_data.py'],['polar_angular_seed.py','data'],['gale_chords.py',32],['-c','from gale_quota_data import put;from refined_cnf import load;put(list(zip(*load(False))))'],['polar_seed_cones.py']):run([sys.executable,*s])
 run(['g++','-O3','-std=c++17','gale_polar3_seed_cone.cpp','-o','/tmp/ico_polar3conecsp'])
 X=run(['/tmp/ico_polar3conecsp',3000000,5],input=Path('/tmp/ico_polar3_sameonly.dat').read_text(),text=True,capture_output=True).stdout.splitlines();assert len(X)==48 and len({s.split()[0]for s in X})==48 and all(s.endswith(' NONE')for s in X)
 print('PASS all 48 seeded geometry cases close, hence all 178 exactly-three-short planar polar dictionaries ruled out.',flush=True)
if __name__=='__main__':main()
