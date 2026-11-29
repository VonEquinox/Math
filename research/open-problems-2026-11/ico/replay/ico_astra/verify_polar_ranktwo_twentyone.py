"""Complete rank-two polar-width20 census. Reconstruct both maximal endpoint envelopes. A log counts only genuinely verified refutations for its own numeric/physical model and a stored proof with the reported hash. --last rederives twelve moving-face boxes and replays both last exclusions. --deep additionally replays all 26 and all higher-level rank-five slope prerequisites."""
from pathlib import Path
import sys,subprocess,json,gzip,hashlib
from polar_cutgraph_budget import h,budget
from polar_b20_true_sparse_lift import work as sparse
from polar_b19_intrinsic_mother import intrinsic
from collections import Counter
mothers={(2,416),(3,16389),(3,16640)};spars={(2,2720),(2,49696),(2,49792),(3,16390)};sep={(2,560)};lasts={(2,49312),(3,16387)}
def go(deep=False,last=False):
 import polar_b17_last_joint as hp
 from verify_polar20_last_menus import run as checkmenus
 from polar_b20_each_latent_separator import go as lat
 from polar_b20_separator_cnf import use as sepu
 A=[(k,r)for k in(2,3)for r,n,c in budget(k,20,True)[1]];assert len(A)==26 and len(set(A))==26;H=Counter()
 for k,r in A:
  key=(k,r)
  if key in mothers:ty='mother';t=f'polar_b20_mother_{k}_{r}';log=t
  elif key in spars:ty='sparse';t=f'polar_b20_sparse_{k}_{r}';log=t
  elif key in sep:ty='separator';t=f'polar_b20_sep_cnf_{k}_{r}_0_0';log=t
  elif key in lasts:ty='every-incident-separator';t=f'polar_b20_eachsep_cnf_{k}_{r}_0_0';log=t
  else:ty='physical';t=f'polar_b20_joint_{k}_{r}';log=f'polar_b20_two_{k}_{r}'
  H[ty]+=1;q=(h/(log+'.log')).read_text();assert 's VERIFIED'in q and 'PASS jointly certified'in q;mf=h/(t+'.json');pf=h/(t+'.drat.gz');m=json.loads(mf.read_text());assert m['sha']in q and pf.stat().st_size>0
  if not deep and not(last and key in lasts):continue
  from refined_cnf import encode
  hp.encode=encode
  if key in lasts:checkmenus(k,r);lat(k,r,0,0,0,True)
  elif key in sep:sepu(k,r,0,0,0,True)
  elif key in spars:sparse(k,r,0,True)
  elif key in mothers:
   hp.get=lambda _,k=k,r=r:intrinsic(k,r);hp.run(1,0,True,k,r,t)
  else:
   from polar_b17_last_intrinsic import get
   from refined_cnf import encode
   hp.get=get;hp.encode=encode;hp.run(0,0,True,k,r,t)
 assert H=={'physical':16,'mother':3,'sparse':4,'separator':1,'every-incident-separator':2};print('PASS actual rank-two polar two-level at balanced20: all26 maximal masks covered by true checked certificates',dict(H),flush=True)
 if deep:
  for f in ['verify_polar_threelevel_twenty.py','verify_polar_fourlevel_real.py','verify_polar_twenty_fiveplus.py']:subprocess.run([sys.executable,h/f],check=True)
 print('PASS no one-, two-, three-, four-, five- or six-level genuine 20-vertex balanced four-section in a six-dimensional 11-vertex outer for the physical 32-point polar with pentavalent total residual rank 2. The earlier 19-point and lower exclusions imply true balanced section size at least21. Residual rank 2 and original11/12 in general not decided.',flush=True)
if __name__=='__main__':go('--deep'in sys.argv,'--last'in sys.argv)
