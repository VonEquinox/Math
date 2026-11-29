from pathlib import Path
from rank9_critical_transfer import A
from m43_pairinc_modes import params
import os,sys,subprocess as sp,re
W=Path(__file__).resolve().parent;D=Path('/tmp/euler_nmf_work');ev=dict(os.environ,**params(227));LS=[('10x9',3565),('10x9',3854),('9x9',40),('9x9',723)]
for k,j in LS:
 p,q=map(int,k.split('x'));T=len(A(p,q));sets=[];counts=[]
 for v in ['exterior','markfamily']:
  r=sp.run([D/f'r8_43gen_{v}',*map(str,[p,q,7,43,j,T])],env=ev,capture_output=True,check=True);z=r.stderr.decode();print('native',k,j,v,re.search(r'(?:MARK-DOMAIN|EXTERNAL-BUDGET|FAN-WINDOW|THIN-PRESSURE|JOINT-ORDER) [^ ]+',z)[0],flush=True);sets.append(set(r.stdout.splitlines()));counts.append(int(re.search(r'visits (\d+)',z)[1]))
 assert sets[1]<=sets[0]and counts[1]<=counts[0]
 data=b''.join(s+b'\n'for s in sorted(sets[0]-sets[1]));n=len(sets[0]-sets[1])
 for prog,args in[(W/'rank7fresh35/universal_colors7.bin',[p,q,8]),(D/'r8_43post',[p,q]),(D/'sig8groups',[p,q]),(W/'rank8pilot42/exp.bin',[p,q])]:r=sp.run([prog,*map(str,args)],input=data,capture_output=True,check=True);data=r.stdout
 assert not data;print('FULL',k,j,counts,len(sets[0]),len(sets[1]),'removed separately verified',n,flush=True)
print('PASS complete four original mask trees with immediate predecessor',flush=True)
