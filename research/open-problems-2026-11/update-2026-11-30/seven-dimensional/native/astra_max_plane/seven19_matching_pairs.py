"""Conditional exact point-price relaxation for two fixed matched triples; every strictly priced pair NO is valid for the full unprojected 7D cover. Target '-' consumes whichever central-three families are still unresolved in the one-fixed stage."""
from seven19_matching_hull import init
from pathlib import Path
import numpy as np,json,sys,os,time
from scipy.optimize import linprog,milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix

def go(ty,dr,gg,mm,target='-',stop='30000'):
 r=Path(dr);g,mode=int(gg),int(mm);D,W,cs,cent,counts,oracle,ft,cf=init(ty,dr,mode,g);A,I,ST,GA,LX=cf;pr=r/f'{ty}-back-g{g}-m{mode}';pred=r/f'{ty}-back2-g{g}-m{mode}';pred.mkdir(exist_ok=True);src=sorted(pr.glob('y*.json'));old=sorted(pred.glob('y*.json'));C=sorted(set(range(len(W[1])))&set(cent)&set((json.loads((pr/'left').read_text())if target=='-'else list(map(int,target.split(','))))));pool=set(range(0,len(W[2]),max(1,len(W[2])//18)));ds=[set()for t in counts];start=time.monotonic();D0=np.zeros((len(C),len(W[0])),dtype=bool);fr=[];ww=len(old)
 def add(y):
  b,s=oracle(y);v=[q@y for q in W];mt=int(v[2].max());pool.add(int(v[2].argmax()));
  for k,q in enumerate(s):ds[k].add(q)
  cost=int(y@D)-mt-sum(a*t for a,t in zip(b,counts));return cost-np.add.outer(v[1][C],v[0]);
 add(np.zeros(len(D),dtype='i'))
 for p in src+old:D0|=add(np.array(json.loads(p.read_text()),dtype='i'))>0
 print('complete native 2-triple starts',C,'by center',[(j,int((~D0[i]).sum()))for i,j in enumerate(C)],'saved',len(src),len(old),'time',round(time.monotonic()-start,1),flush=True);count=0
 def witness(ii,hh,var,ss,ds0):
  val=np.rint(var).astype(int)
  if any(abs(var-val)>1e-8)or sum(val)!=1+sum(counts):return False
  rem=[];left=list(val);front=left[:len(ss)];left=left[len(ss):];b=[I[i] for k,z in enumerate(front)for _ in range(z)for i in cs[2][ss[k]]];assert len(b)==3;sel=[I[i] for i in cs[1][ii]]+[I[i]for i in cs[0][hh]]+b
  for h,d in zip(ds0,counts):
   z=left[:len(h)];left=left[len(h):];assert sum(z)==d;sel += [int(h[j])for j,n in enumerate(z)for _ in range(n)]
  assert not left and len(sel)==14;pts=np.arange(1,128);RR=A[sel];X=np.unpackbits(RR['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];coverage=X.sum(axis=0)+sum((pts>>a^pts>>b)&1 for a,b in GA);assert coverage.min()>=7;sol={'tree':ty,'edges':GA,'native_mask_hex':[hex(int(a)+(int(b)<<64))for a,b in RR['mask']],'coverage':coverage.tolist()};(pred/'WITNESS.json').write_text(json.dumps(sol));print('NATIVE REAL 19/7 WITNESS',ii,hh,flush=True);return True
 for i,c in enumerate(C):
  for k in range(len(W[0])):
   if D0[i,k]:continue
   if count>=int(stop):break
   rhs=D-W[0][k]-W[1][c];count+=1
   for it in range(160):
    ss=np.array(sorted(pool),dtype=int);ds0=[np.array(sorted(v),dtype=int)for v in ds];groups=[W[2][ss]]+[ft(z)for z in ds0];qs=[1,*counts];n=sum(map(len,groups));eq=np.zeros((len(qs),n+1));ix=0
    for jj,a in enumerate(groups):eq[jj,ix:ix+len(a)]=1;ix+=len(a)
    X=np.concatenate(groups);ans=linprog(np.r_[np.zeros(n),1.],A_ub=csc_matrix(np.c_[-X.T,-np.ones(len(rhs))]),b_ub=-rhs,A_eq=csc_matrix(eq),b_eq=qs,bounds=(0,None),method='highs');assert ans.success
    if ans.fun<1e-8:
     if witness(c,k,ans.x[:-1],ss,ds0):return
     fr.append((c,k));print('fractional pair',c,k,it,'progress',int(D0.sum()),len(fr),flush=True);break
    y=np.rint(-ans.ineqlin.marginals*2e6).clip(0,None).astype('i');cap=add(y);new=(cap>0)&~D0
    if new.any():(pred/f'y{ww:05}.json').write_text(json.dumps(y.tolist(),separators=(',',':')));ww+=1;D0|=new;print('pair price',c,k,it,'new',int(new.sum()),'left',int((~D0).sum()),'gap',int(cap[new].min()),flush=True)
    if D0[i,k]:break
  if count>=int(stop):break
 status={str(c):np.flatnonzero(~D0[i]).tolist()for i,c in enumerate(C)};(pred/'open.json').write_text(json.dumps(status,separators=(',',':')));(pred/'relaxed.json').write_text(json.dumps(fr));print('summary pairs',int(D0.sum()),len(fr),int((~D0).sum()),flush=True)
if __name__=='__main__':go(*sys.argv[1:])
