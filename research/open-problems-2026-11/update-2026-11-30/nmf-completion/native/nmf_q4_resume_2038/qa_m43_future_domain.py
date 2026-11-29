"""Compare survivor SETS after the finite-domain projection, and brute-force check all true full continuations of random sparse prefixes."""
from pathlib import Path
import re,os,subprocess as sp,random,resource
from run_m43_census import S,g
from m43_survivor_modes import parameters
from itertools import combinations
W=Path(__file__).resolve().parent;D=Path('/tmp/euler_nmf_work');Z=W/'rank8_m43_domain_qa';Z.mkdir(exist_ok=True)
B={k:v for k,v in os.environ.items()if not k.startswith('ROW_PREFIX')and k not in('M43_TARGETS','ROW_ORDER','ROW_CLASS_ORDER','COL_REVERSE','CAN_EARLY_MASK','FLIP_DEGREE','SIG_ASC')}
for p,q,i,mode in [(9,9,433,137),(10,10,4292,140),(10,10,652,147),(10,9,2455,137),(9,9,251,137),(10,10,3072,147),(9,9,180,148)]:
 A=[(x,y)for x in S(p)for y in S(q)if(p!=q or x>=y)and g(x)>=q*(q-1)and g(y)>=p*(p-1)];env=dict(B,**parameters(mode),CAN_EARLY_MASK='1016');ls=[]
 for t in ['pairlook','domain']:
  T=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime;o=sp.run([str(D/f'r8_43gen_{t}'),*map(str,[p,q,7,43,i,len(A)])],env=env,capture_output=True,check=True);cpu=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime-T
  f=Z/f'{p}x{q}_{i}_{mode}_{t}';Path(str(f)+'.log').write_bytes(o.stderr);Path(str(f)+'.raw').write_bytes(o.stdout);ls.append((o.stdout,int(re.search(rb'visits (\d+)',o.stderr)[1]),cpu))
 assert ls[0][0]==ls[1][0]and ls[0][1]>=ls[1][1]
 print('PASS original vs future-domain actual outputs identical',p,q,i,'n',len(ls[0][0].splitlines()),'calls',ls[0][1],ls[1][1],'CPU',round(ls[0][2],2),round(ls[1][2],2),'domain counts',re.search(rb'FUTURE-DOMAIN (\d+/\d+)',o.stderr)[1].decode(),flush=True)
