"""Low-memory complete fixed-graph pruning AFTER true low-tail test: map the 1524+ catalog, use only integer prices for deletion, switch to sparse integer proofs or verified positive witnesses. No LP status is a negative result."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from scipy.optimize import linprog,milp,LinearConstraint,Bounds
import numpy as np,sys,os,json,subprocess,warnings
warnings.filterwarnings('ignore');P=Path(__file__).parent;E=list(combinations(range(8),2));N=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)]);dt=np.dtype([('h','<u8',(2,)),('v','i1',(9,)),('cost','<i2'),('pad','u1')]);assert dt.itemsize==28
def go(server,cat,g,k,m,folder,nt,lowdir,MiP,rd):
 def cmd(q):server.stdin.write(q+'\n');server.stdin.flush();return np.fromstring(server.stdout.readline(),sep=' ',dtype=np.int64)
 ed=[j for j in range(28)if g>>j&1];p=len(ed);t=m-p;r=np.maximum(0,k-sum((N[:,i]+N[:,j]==1).astype(int)for i,j in (E[j]for j in ed)));assert r.shape==(127,);lb,n=map(int,cmd(f'G {g} {k} {m}'));ny=n
 if os.environ.get('SEVEN_19_PRUNE_GIRTH'):
  from seven19_graph_transfer import forbidden_fold
  folds=forbidden_fold(g);n=int(cmd('F '+str(len(folds))+' '+' '.join(str(i)for s in folds for i in(s&((1<<64)-1),s>>64)))[0])
 proof=[];rng=np.random.default_rng(rd+g);sw=lowdir/f'g{g}.p';prior=np.loadtxt(sw,dtype=np.int64,ndmin=2)[:,1:]if sw.exists()else []
 def yy(op,y,top=60):return cmd(op+' '+str(top)+' '+' '.join(map(str,y)))
 def elim(y):
  nonlocal n
  M,S,n=map(int,yy('D',y,0));assert S==r@y;proof.append(np.array(y).tolist());return n==0
 def native(js):return np.unpackbits(np.ascontiguousarray(cat[js]['h']).view(np.uint8).reshape(-1,16),axis=1,bitorder='little')[:,1:]
 def indices():
  v=cmd('I');assert v[0]==len(v)-1==n;return v[1:]
 def end(st):
  folder.mkdir(exist_ok=True,parents=True)
  (folder/f'g{g}.json').write_text(json.dumps(dict(g=g,k=k,m=m,lb=lb,status=st,n=n,girth=bool(os.environ.get('SEVEN_19_PRUNE_GIRTH')),weights=proof),separators=(',',':'))+'\n');print(g,p,lb,ny,n,st,flush=True);return st
 for y in prior[:10]:
  if elim(y):return end('dual-no')
  if n<12000:break
 Js=None;best=0
 for run in range(nt):
  if n<=10000:Js=indices()
  else:Js=np.unique(cmd(f'R 350 {int(rng.integers(2**30))}'))
  dV=np.maximum(.01,r+rng.normal(0,[0,.05,.15,.25,.5,.9,.15][run%7],127))
  for it in range(40):
   A=native(Js);z=linprog(-dV,A_ub=A,b_ub=np.ones(len(A)),bounds=(0,1),options=dict(threads=1));assert z.success;y=np.rint(z.x*1000000).astype(int)
   if len(Js)==n:break
   M,S,h,*wi=yy('P',y,36);assert h==len(wi)
   if M<=1000001:break
   K=np.union1d(Js,wi)
   if len(K)==len(Js):break
   Js=K
  if elim(y):return end('dual-no')
 if n<int(os.environ.get('SEVEN_MAP_OUT_LIMIT',30000)):
  J=indices();X=native(J);W=np.packbits(np.c_[np.zeros(n,dtype=np.int8),X],axis=1,bitorder='little');folder.mkdir(exist_ok=True,parents=True);np.savez_compressed(folder/f'g{g}.npz',v=cat[J]['v'],bits=W,weights=np.array(proof),remainder=t,req=r,complete=(lb>=1524))
  if MiP and n<4000:
   B=np.vstack([np.ones(n),X.T]);z=milp(rng.random(n),integrality=np.ones(n),bounds=Bounds(0,t),constraints=LinearConstraint(B,np.r_[t,r],np.r_[t,np.full(127,np.inf)]),options=dict(threads=1,time_limit=MiP,mip_rel_gap=1.))
   if z.x is not None:
    u=np.rint(z.x).astype(int);assert B[0]@u==t and min(B[1:]@u-r)>=0;L=[dict(den=1,mult=1,normal=[int(i in E[j])for i in range(7)])for j in ed]+[dict(den=int(cat[J[i]]['v'][0]),normal=list(map(int,cat[J[i]]['v'][1:8])),mult=int(u[i]))for i in np.flatnonzero(u)];cover=[sum(h['mult']for h in L if sum(c for j,c in enumerate(h['normal'])if x>>j&1)==h['den'])for x in range(128)];assert min(cover[1:])>=k and cover[0]==0;dest=P/'certificate_examples'/f'small7_k{k}_m{m}_native_mapped.json';dest.write_text(json.dumps(dict(n=7,k=k,m=m,planes=L),separators=(',',':'))+'\n');return end('YES')
 return end('open')
if __name__=='__main__':
 files,folder,low=sys.argv[1:4];pmin,pmax,nt,mip,seed=map(int,sys.argv[4:]);S=np.loadtxt(files,dtype=int,ndmin=2);S=[int(g)for g,p,tr in S if pmin<=p<=pmax];r=np.random.default_rng(seed);r.shuffle(S);cat=np.memmap('/tmp/s7cost1524.bin',dtype=dt,mode='r');proc=subprocess.Popen(['/tmp/s19q','/tmp/s7cost1524.bin'],stdin=-1,stdout=-1,text=True)
 for g in S:
  if (Path(folder)/f'g{g}.json').exists():continue
  if go(proc,cat,g,7,19,Path(folder),nt,Path(low),mip,seed)=='YES':break
