"""PairInc and Dual run the EXACT SAME unbounded branches/counters as original; CPU user seconds reported via getrusage children per run, never counted as a proof indicator."""
from pathlib import Path
import re,os,subprocess as sp,resource,time
from run_m43_census import S,g
from m43_survivor_modes import parameters
W=Path(__file__).resolve().parent;D=Path('/tmp/euler_nmf_work');Z=W/'rank8_m43_pairincidence_qa';Z.mkdir(exist_ok=True)
B={k:v for k,v in os.environ.items()if not k.startswith('ROW_PREFIX')and k not in('M43_TARGETS','ROW_ORDER','ROW_CLASS_ORDER','COL_REVERSE','CAN_EARLY_MASK','FLIP_DEGREE','SIG_ASC')}
for p,q,i,mode in [(9,9,433,137),(10,10,4292,140),(10,10,652,147),(10,9,2455,137),(9,9,251,137),(10,10,3072,147)]:
 A=[(a,b)for a in S(p)for b in S(q)if(p!=q or a>=b)and g(a)>=q*(q-1)and g(b)>=p*(p-1)];n=None;env=dict(B,**parameters(mode),CAN_EARLY_MASK='1016');tt=[]
 for h in ['deepcan','pairinc_dual','pairinc']:
  start=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime;rr=sp.run([str(D/('r8_43gen_'+h)),*map(str,[p,q,7,43,i,len(A)])],env=env,capture_output=True,check=True)
  cpu=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime-start;tt.append(round(cpu,3))
  pref=Z/f'{p}x{q}_{i}_{mode}_{h}';Path(str(pref)+'.log').write_bytes(rr.stderr);Path(str(pref)+'.raw').write_bytes(rr.stdout)
  if n is None:n=rr.stdout,rr.stderr
  else:assert n==(rr.stdout,rr.stderr),'raw bytes, visits or deductions differ'
 print('PASS full tree all bytes/counters equal',p,q,i,'visits',int(re.search(rb'visits (\d+)',n[1])[1]),'outputs',len(n[0].splitlines()),'CPU ref-dual-opt',tt,flush=True)
