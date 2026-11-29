from pathlib import Path
from collections import Counter
import re,os,subprocess as sp,time,resource
from m43_survivor_modes import parameters
from run_m43_census import S,g
W=Path(__file__).resolve().parent;D=Path('/tmp/euler_nmf_work');Z=W/'rank8_m43_three_local_qa';Z.mkdir(exist_ok=True)
envbase={k:v for k,v in os.environ.items()if not k.startswith('ROW_PREFIX')and k not in ('M43_TARGETS','M43_CLASS_BUDGET','FLIP_DEGREE','SIG_ASC','ROW_CLASS_ORDER','ROW_ORDER','COL_REVERSE','CAN_EARLY_MASK')}
for p,q,i,mode in [(10,10,4292,140),(9,9,251,137),(10,9,2455,137),(9,9,795,137),(10,10,652,147),(9,9,45,147),(10,10,3072,147),(9,10,1100,145)]:
 A=[(a,b)for a in S(p)for b in S(q)if(p!=q or a>=b)and g(a)>=q*(q-1)and g(b)>=p*(p-1)];B=dict(envbase,**parameters(mode),CAN_EARLY_MASK='1016');rr={};nn={};cpu={}
 for s in ['pairinc','three_local']:
  pref=f'{p}x{q}_{i}_{mode}_{s}';L=Z/(pref+'.log');Y=Z/(pref+'.raw')
  if not L.exists()and s=='pairinc':
   for old in [W/'rank8_m43_pairincidence_qa',W/'rank8_m43_threehelly_qa']:
    if (old/L.name).exists():L.write_bytes((old/L.name).read_bytes());Y.write_bytes((old/Y.name).read_bytes());break
  if not L.exists():
   x=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime;t=sp.run([str(D/('r8_43gen_'+s)),*map(str,[p,q,7,43,i,len(A)])],env=B,capture_output=True,check=True);cpu[s]=round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime-x,3);L.write_bytes(t.stderr);Y.write_bytes(t.stdout)
  rr[s]=Counter(Y.read_bytes().splitlines());nn[s]=int(re.search(rb'visits (\d+)',L.read_bytes())[1])
 assert nn['three_local']<=nn['pairinc'] and not rr['three_local']-rr['pairinc'];extra=rr['pairinc']-rr['three_local']
 x=b''.join(w+b'\n'for w,c in extra.items()for _ in range(c));st=[len(x.splitlines())]
 for pr,arg in [(W/'rank7fresh35/universal_colors7.bin',[p,q,8]),(D/'r8_43post',[p,q]),(D/'sig8groups',[p,q]),(W/'rank8pilot42/exp.bin',[p,q])]:
  r=sp.run([str(pr),*map(str,arg)],input=x,capture_output=True,check=True);x=r.stdout;st.append(len(x.splitlines()))
 assert not x and r.stderr.decode().strip().endswith('failed 0')
 print('PASS',p,q,i,'native whole trees',nn,'local3',re.search(rb'LOCAL3 (\S+)',L.read_bytes())[1].decode(),'raw',tuple(sum(a.values())for a in rr.values()),'independently closed discarded',st,'CPU',cpu,flush=True)
