"""Run identical native trees with and without the joint vertex-cover cardinality/weighted-capacity prune, plus all four independent downstream certificates if any leaves differ."""
from pathlib import Path
import subprocess as sp,re,os,resource
from run_m43_census import S,g
from m43_survivor_modes import parameters
W=Path(__file__).resolve().parent;D=Path('/tmp/euler_nmf_work');Z=W/'rank8_m43_suffix3_qa';Z.mkdir(exist_ok=True)
B={k:v for k,v in os.environ.items()if not k.startswith('ROW_PREFIX')and k not in('M43_TARGETS','M43_CLASS_BUDGET','ROW_ORDER','ROW_CLASS_ORDER','COL_REVERSE','CAN_EARLY_MASK','FLIP_DEGREE','SIG_ASC')}
for p,q,i,mode in [(9,9,433,137),(10,10,4292,140),(10,10,652,147),(10,9,2455,137),(9,9,251,137),(10,10,3072,147)]:
 A=[(x,y)for x in S(p)for y in S(q)if(p!=q or x>=y)and g(x)>=q*(q-1)and g(y)>=p*(p-1)];env=dict(B,**parameters(mode),CAN_EARLY_MASK='1016');outs=[]
 for t in ['pairlook','suffix3']:
  T=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime;o=sp.run([str(D/f'r8_43gen_{t}'),*map(str,[p,q,7,43,i,len(A)])],env=env,capture_output=True,check=True);cpu=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime-T
  f=Z/f'{p}x{q}_{i}_{mode}_{t}';Path(str(f)+'.log').write_bytes(o.stderr);Path(str(f)+'.raw').write_bytes(o.stdout);outs.append((set(o.stdout.splitlines()),int(re.search(rb'visits (\d+)',o.stderr)[1]),cpu))
 x,y=outs;assert y[0]<=x[0]and y[1]<=x[1];lost=x[0]-y[0];z=b''.join(a+b'\n'for a in sorted(lost));counts=[]
 for bb,aa in [(W/'rank7fresh35/universal_colors7.bin',[p,q,8]),(D/'r8_43post',[p,q]),(D/'sig8groups',[p,q]),(W/'rank8pilot42/exp.bin',[p,q])]:
  oo=sp.run([str(bb),*map(str,aa)],input=z,capture_output=True,check=True);z=oo.stdout;counts.append(len(z.splitlines()))
 assert not z
 print('PASS',p,q,i,'raw survivors before/new',len(x[0]),len(y[0]),'node visits,CPU',x[1],y[1],round(x[2],3),round(y[2],3),'eliminated leaves independent stages',counts,'native calls,prunes,timeouts',re.search(rb'EXACT-SUFFIX3 (\d+/\d+/\d+)',o.stderr)[1].decode(),flush=True)
