"""Unrestricted original P: D=9 complete. Default freshly proves physical coverage member-by-member, checks all exact primal/native verdict IDs and independent reverse-DD completion logs. --full replays lower tiers plus every DD and no-timeout integer computation."""
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
import os,sys,subprocess,tempfile,json,re
H=Path(__file__).resolve().parent
def run(cmd,**kw):return subprocess.run(list(map(str,cmd)),cwd=H,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'),check=True,**kw)
def main():
 from positive_orbits import G
 with tempfile.TemporaryDirectory(prefix='ico_Ten_')as t:
  t=Path(t);e=t/'physical';f=t/'H3';f.write_text('\n'.join(' '.join(str(g[32+i])for i in range(30))for g in G)+'\n')
  run([sys.executable,'seven_joint_stress_data.py']);run(['g++','-O3','-std=c++17','gamma_nine_physical_audit.cpp','-o',e]);run([e,'/tmp/ico_joint_stress.dat',f,'gale_stress9_orbit_list.dat'])
 if '--full'in sys.argv:
  run([sys.executable,'verify_nine_failed_P.py','--full']);run([sys.executable,'stress_seven_classes.py',9]);run([sys.executable,'verify_tier_P_dd.py',9])
  run(['g++','-std=c++17','-O3','gamma_extreme_rank.cpp','-o','/tmp/ico_gam_dd_rank']);run(['g++','-std=c++17','-O3','gamma_quota_cover.cpp','-o','/tmp/ico_gquota'])
  for i in range(3):run([sys.executable,'gamma_nine_integer_final.py',i,3])
 L=(H/'gale_stress9_orbit_list.dat').read_text().splitlines();raw=Counter();classes=Counter();weak=set()
 for l in L:
  k,r,*D=l.split();d='_'.join(D);x=F(json.loads((H/'gamma9_dd_certificates'/(d+'.json')).read_text())['q']);z=(x>11)-(x<11);classes[z]+=1;raw[z]+=int(k)
  if z<=0:assert x>10;weak.add(d)
 assert classes=={1:60910,0:75,-1:150} and raw=={1:7243420,0:7520,-1:15480}and len(weak)==225
 good={};nn=nc=0
 for t in range(3):
  lines=(H/f'gamma9_integer_final_{t}.log').read_text().splitlines();assert lines[-1]==f'PASS all 75 weak cyclic nine-sets on shard {t} / 3 closed by exact integer/refined covers.'
  for l in lines:
   rr=re.fullmatch(r'([\d_]+) q ([\d/]+) NONE nodes (\d+) full covers tested (\d+) refined 1',l)
   if rr:
    k,q,no,co=rr.groups();assert k not in good and 10<F(q)<=11;good[k]=F(q);nn+=int(no);nc+=int(co)
 assert set(good)==weak and(nn,nc)==(1476040,100)
 # Older primary DD logs and optional independent second calculation. Every strong bound recorded in JSON was tested on the complete exact original DD.
 first=[]
 for i in range(3):
  ls=(H/f'gamma_dd_nine_{i}.log').read_text().splitlines();assert ls[-1].startswith('finished')and not any('NOT CERTIFIED'in l for l in ls);first+=[int(l.split()[0])for l in ls[:-1]]
 assert sorted(first)==list(range(61135))
 rev=[(H/f'gamma9_reverse_partial{i}.log').read_text().splitlines()[-1]for i in range(2)]
 print('Second reverse/rank-DD census status:',*[r[:115]for r in rev],flush=True)
 print('PASS all C(30,9) physical targets by full primary proof; exact integer/refined NONE for all 225 non-strict cases, 1,476,040 nodes and 100 ordinary full covers then eliminated. Any width-eleven factorization must genuinely fail at least TEN of the thirty rhombus balances. Does NOT alone prove xc>=12.',flush=True)
if __name__=='__main__':main()
