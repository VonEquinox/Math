"""Exact one-/two-cell capacity transfer for residual genuine failure ten-sets of original P. Optimize only as a proposal: every resulting sparse nonnegative integer functional is evaluated on all exact Gamma_D support rectangles. Multiplicities are not forbidden in each certificate. --prepare regenerates the conservative global residual without crediting other local screens."""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
import os,sys,json,time,subprocess
h=Path(__file__).resolve().parent;D=h/'ten_refined';D.mkdir(exist_ok=True)
def prepare():
 old={};missing={};done=set();W={}
 for f in h.glob('gamma_dd_ten_*.log'):
  for line in f.open():
   a=line.split()
   if len(a)>3 and a[2]=='demand':
    j=int(a[0]);n,_,d=a[3].partition('/');d=int(d or 1);n=int(n);old[j]=a[1];W[j]=(n>11*d)-(n<11*d), (n>10*d)-(n<10*d), n/d
   if a[:2]==['NOT','CERTIFIED']:missing[int(a[2])]=a[3]
 for f in h.glob('gamma10_weak_*log'):
  for l in f.open():
   a=l.split();
   if a[:1]==['CERT_OR_OPEN']and a[-1]=='NONE':j=int(a[1]);assert old[j]==a[2];done.add(j)
 assert set(old)|set(missing)==set(range(169640))and not set(old)&set(missing)
 x=[(j,k,W[j][2])for j,k in old.items()if W[j][0]<=0 and j not in done]+[(j,k,0.0)for j,k in missing.items()];x.sort(key=lambda t:(t[2],t[0]));(D/'todo.dat').write_text(''.join(f'{j} {d} {q:.14g}\n'for j,d,q in x));print('PASS strict original singleton LP',sum(w[0]>0 for w in W.values()),'exact previous quota-DFS irreducible NONE',len(done),'uncovered including numerical exceptions',len(x),'of169640 genuine ten-set orbits',flush=True)
def indices():
 from gamma_dd_weak import pairs
 import numpy as np
 X=np.array([(i,j)for i,a in enumerate(pairs())for j in a],dtype=np.int32);return X[:,0].copy(),X[:,1].copy()
def calc(d,pp,qq,rounds,spill):
 import numpy as np
 from scipy.optimize import linprog
 import scipy.sparse as sp
 from gamma_dd_census import er,ec,catalog,weights,E
 Y,nray,_=catalog(d,'/tmp/ico_gam_dd_rank');V=np.asarray(Y,dtype=np.uint64);M=((V[:,0]>>er)&(V[:,1]>>ec)&1).astype(np.uint8);F0,ix=np.unique(np.packbits(M,axis=1),axis=0,return_index=True);# cells with identical allowed rectangle sets are redundant at demand one
 P=sorted(int(i)for i in ix);pairs=[];seen=set();A=M[P];b=np.ones(len(P));r=len(d);best=0.;wt=None;nc=len(Y)
 for it in range(rounds+1):
  lp=linprog(np.ones(nc),A_ub=-sp.csc_matrix(A.astype(float)),b_ub=-b,bounds=(0,None),method='highs');assert lp.success,lp.message
  w=np.maximum(0,-lp.ineqlin.marginals);W=np.rint(w*10**8).astype(np.int64);load=W@A;de=int(W@b.astype(np.int64));ca=int(max(load));assert ca>0
  if de>11*ca or de/ca>best:
   og=[[P[i],int(v)]for i,v in enumerate(W[:len(P)])if v>0];tu=[[e,f,int(v)]for (e,f),v in zip(pairs,W[len(P):])if v>0];wt=(de,ca,og,tu);best=de/ca
  if de>11*ca:break
  x=lp.x;idem=np.where(x>1.e-9)[0];H=M[:,idem].astype(float);HX=H*x[idem];L=HX.sum(axis=1);J=HX@H.T;v=L[pp]+L[qq]-J[pp,qq];I=np.where(v<2-1.e-6)[0];
  if not len(I):break
  take=[];packs=set()
  for a in I[np.argsort(v[I])]:
   p,q=int(pp[a]),int(qq[a]);u=(p,q)
   if u in seen:continue
   arr=M[p]|M[q];pk=np.packbits(arr).tobytes()
   if pk in packs:continue
   packs.add(pk);take.append(arr);pairs.append(u);seen.add(u)
   if len(take)==spill:break
  if not take:break
  A=np.concatenate((A,np.stack(take)));b=np.concatenate((b,np.full(len(take),2)))
 de,ca,wu,wp=wt;return {'key':'_'.join(map(str,d)),'nr':nray,'ny':nc,'cost':[de,ca],'w1':wu,'w2':wp,'round':it,'npair':len(pairs)}
def run(k,step,rounds,spill,limit):
 pp,qq=indices();res=Counter();lf=D/f'refined_{k}_{step}.jsonl';done=set()
 if lf.exists():done={json.loads(l)['key']for l in lf.open()if l.endswith('\n')}
 with lf.open('a')as out:
  for i,l in enumerate((D/'todo.dat').open()):
   if i%step!=k or (limit and i>=limit):continue
   j,dk,old=l.split();
   if dk in done:continue
   try:r=calc(list(map(int,dk.split('_'))),pp,qq,rounds,spill);r['index']=int(j);de,ca=r['cost'];q=de/ca;s='STRICT'if de>11*ca else'weak';print(i,j,dk,'old',old,'new',round(q,8),s,r['round'],r['npair'],flush=True);res[s]+=1;out.write(json.dumps(r,separators=(',',':'))+'\n');out.flush()
   except Exception as e:print('not certified',i,j,dk,repr(e),flush=True);res['ERR']+=1
 print('PASS only exact recomputed de>11ca counted',res,flush=True)
if __name__=='__main__':
 if sys.argv[1]=='--prepare':prepare()
 else:run(*map(int,sys.argv[1:]))
