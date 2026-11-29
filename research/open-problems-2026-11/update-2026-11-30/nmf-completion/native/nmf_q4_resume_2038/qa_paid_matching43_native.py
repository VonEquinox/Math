from pathlib import Path
from rank9_critical_transfer import A
from m43_pairinc_modes import params
import os,sys,time,subprocess as sp,re,json
W=Path.cwd();D=Path('/tmp/euler_nmf_work')
def run(key,j,order,mod,res):
 p,q=map(int,key.split('x'));env=dict(os.environ,**params(order));T=len(A(p,q))
 if mod:env.update(ROW_PREFIX_MOD=str(mod),ROW_PREFIX_ID=str(res),ROW_PREFIX_DEPTH='4')
 G=[]
 for nm in ['exterior','paidmatching']:
  t=time.monotonic();exec=D/f'r8_43gen_{nm}';a=sp.run([exec,*map(str,[p,q,7,43,j,T])],env=env,capture_output=True,check=True);z=a.stderr.decode()
  lines=set(a.stdout.splitlines());n=int(re.search(r'visits (\d+)',z)[1]);extra=re.search(r'PAID-MATCH ([^ ]+)',z)
  G.append((n,lines));print('native',key,j,order,mod,res,nm,'seconds',round(time.monotonic()-t,3),'visited',n,'emit',len(lines),'new calls/rej/leaf/stages/giveups',extra[1]if extra else'-',flush=True)
 n,u=G[0];y,v=G[1];assert y<=n and v<=u;d=u-v;data=b''.join(w+b'\n'for w in sorted(d))
 for prog,args in[(W/'rank7fresh35/universal_colors7.bin',[p,q,8]),(D/'r8_43post',[p,q]),(D/'sig8groups',[p,q]),(W/'rank8pilot42/exp.bin',[p,q])]:data=sp.run([prog,*map(str,args)],input=data,capture_output=True,check=True).stdout
 assert not data;print('PASS complete fragment',key,j,mod,res,'newly pruned leaves',len(d),'all independently verified universally completable',flush=True)
if __name__=='__main__':
 V=[('10x9',3565,227,0,0),('10x9',3854,227,0,0),('9x9',112,1541,128,0),('9x9',113,1541,128,1),('9x9',718,537,64,3),('9x9',335,228,128,3)]
 for z in V:run(*z)

