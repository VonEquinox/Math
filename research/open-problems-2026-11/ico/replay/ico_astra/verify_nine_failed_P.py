"""Verify the new tier giving at least nine failed P balances; use --full for lower tiers too."""
import os,sys,subprocess,tempfile,json
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
here=Path(__file__).resolve().parent
def main():
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def run(cmd,**kw):return subprocess.run(list(map(str,cmd)),cwd=here,env=env,check=True,**kw)
 if '--full'in sys.argv:
  run([sys.executable,'verify_seven_failed_P.py','--full']);run([sys.executable,'verify_tier_P_dd.py',7])
 run([sys.executable,'stress_seven_classes.py',8]);run([sys.executable,'verify_tier_P_dd.py',8])
 b=Counter();phys=Counter()
 for l in (here/'gale_stress8_orbit_list.dat').read_text().splitlines():
  n,z,*D=l.split();v=F(json.loads((here/'gamma8_dd_certificates'/('_'.join(D)+'.json')).read_text())['q']);k=(v>11)-(v<11);b[k]+=1;phys[k]+=int(n)
 assert b=={1:16388,0:15,-1:13}and phys=={1:1919895,0:1020,-1:810}
 run(['g++','-std=c++17','-O3','gamma_extreme_rank.cpp','-o','/tmp/ico_gam_dd_rank']);run(['g++','-std=c++17','-O3','gamma_quota_cover.cpp','-o','/tmp/ico_gquota'])
 o=run([sys.executable,'gamma_dd_weak.py',8,0,'rank'],text=True,capture_output=True).stdout;print(o,flush=True);assert o.splitlines()[-1]=="{'NONE': 28}"
 print('PASS all 16,416 cyclic eight-sets modulo H3; at least nine genuine P balance failures needed.',flush=True)
if __name__=='__main__':main()
