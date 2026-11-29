from pathlib import Path
from collections import Counter
import re,os,subprocess as sp,resource,time
from run_m43_census import S,g
from m43_survivor_modes import parameters
W=Path(__file__).resolve().parent;D=Path('/tmp/euler_nmf_work');Z=W/'rank8_m43_threehelly_qa';Z.mkdir(exist_ok=True)
while not(D/'r8_43gen_threehelly').is_file():time.sleep(3)
B={k:v for k,v in os.environ.items()if not k.startswith('ROW_PREFIX')and k not in('M43_TARGETS','ROW_ORDER','ROW_CLASS_ORDER','COL_REVERSE','CAN_EARLY_MASK','FLIP_DEGREE','SIG_ASC')}
for p,q,i,mode in [(9,9,251,137),(10,9,2455,137),(9,9,433,137),(9,9,795,137),(9,9,45,147),(9,10,1100,145)]:
 A=[(a,b)for a in S(p)for b in S(q)if(p!=q or a>=b)and g(a)>=q*(q-1)and g(b)>=p*(p-1)];env=dict(B,**parameters(mode),CAN_EARLY_MASK='1016');outs={};cpu={};vis={}
 for h in ['pairinc','threehelly']:
  tag=f'{p}x{q}_{i}_{mode}_{h}';pre=Z/tag;ll=Path(str(pre)+'.log');raw=Path(str(pre)+'.raw')
  if not ll.is_file()and h=='pairinc':
   R=W/'rank8_m43_pairincidence_qa';r=R/(tag+'.log')
   if r.exists():ll.write_bytes(r.read_bytes());raw.write_bytes((R/(tag+'.raw')).read_bytes())
  if not ll.exists():
   start=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime;rr=sp.run([str(D/('r8_43gen_'+h)),*map(str,[p,q,7,43,i,len(A)])],env=env,capture_output=True,check=True);cpu[h]=round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime-start,3);ll.write_bytes(rr.stderr);raw.write_bytes(rr.stdout)
  outs[h]=Counter(raw.read_bytes().splitlines());vis[h]=int(re.search(rb'visits (\d+)',ll.read_bytes())[1])
 assert not(outs['threehelly']-outs['pairinc']) and vis['threehelly']<=vis['pairinc']
 # Independently run four established exact postprocessors on every additionally removed whole shape (when available).
 extra=outs['pairinc']-outs['threehelly'];D0=b''.join(k+b'\n'for k,n in extra.items()for e in range(n));cs=[sum(extra.values())]
 for pr,arg in [(W/'rank7fresh35/universal_colors7.bin',[p,q,8]),(D/'r8_43post',[p,q]),(D/'sig8groups',[p,q]),(W/'rank8pilot42/exp.bin',[p,q])]:
  rr=sp.run([str(pr),*map(str,arg)],input=D0,capture_output=True,check=True);D0=rr.stdout;cs.append(len(D0.splitlines()))
 assert D0==b'' and rr.stderr.decode().strip().endswith('failed 0');print('PASS',p,q,i,'BOTH full nodes',vis,'threeHelly cuts',re.search(rb'3HELLY (\d+/\d+)',ll.read_bytes())[1].decode(),'raw',sum(outs['pairinc'].values()),sum(outs['threehelly'].values()),'replayed on discarded',cs,'CPU',cpu,flush=True)
