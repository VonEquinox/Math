"""Independent C++ variant plus old validation; compares the exact emitted multiset and all unbounded branches on previously catalogued cases, never scores a capped word."""
from collections import Counter
from pathlib import Path
import os,re,sys,time,subprocess as sp
from run_m43_census import S,g
from m43_survivor_modes import parameters
W=Path(__file__).resolve().parent;D=Path('/tmp/euler_nmf_work');Z=W/'rank8_m43_deepcan_qa';Z.mkdir(exist_ok=True)
while not(D/'r8_43gen_deepcan').exists():time.sleep(2)
time.sleep(1)
C={k:v for k,v in os.environ.items()if not k.startswith('ROW_PREFIX')and k not in('M43_TARGETS','ROW_CLASS_ORDER','SIG_ASC','COL_REVERSE','FLIP_DEGREE','ROW_ORDER','CAN_EARLY_MASK')}
for p,q,i,mode in [(9,9,251,137),(10,10,4292,140),(10,10,3072,147),(10,10,652,147),(9,9,433,137),(10,9,2455,137)]:
 A=[(a,b)for a in S(p)for b in S(q)if(p!=q or a>=b)and g(a)>=q*(q-1)and g(b)>=p*(p-1)]
 ref=None;oldn=None
 for mask in [-1,1016]:
  exe=D/('r8_43gen_smalljoint_hw'if mask==-1 else'r8_43gen_deepcan');env=dict(C,**parameters(mode));env['CAN_EARLY_MASK']=str(mask);start=time.monotonic()
  rr=sp.run([str(exe),*map(str,(p,q,7,43,i,len(A)))],env=env,capture_output=True,check=True);elapsed=time.monotonic()-start
  tag=f'{p}x{q}_{i}_{mode}_{mask}';(Z/(tag+'.raw')).write_bytes(rr.stdout);(Z/(tag+'.log')).write_bytes(rr.stderr);cur=Counter(rr.stdout.splitlines());n=int(re.search(rb'visits (\d+)',rr.stderr)[1])
  if ref is None:ref=cur;oldn=n
  else:assert ref==cur and n<=oldn;print('PASS',p,q,i,'emit',sum(cur.values()),'old',oldn,'new',n,'elapsed new',round(elapsed,2),flush=True)
