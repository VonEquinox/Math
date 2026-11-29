"""Find a rigorous original-point price for a residual seed on its point orbits. Actual ≥24-point planes included individually, smaller row counts are credited the best positions in EACH layer independently. No construction is discarded by these separate upper bounds."""
import numpy as np,json,sys
from pathlib import Path
from scipy.optimize import linprog
from seven19_full_axis_micro import high,low
from seven19_seed_price_replay import oracle,E,CUT
import itertools
def go(src,root,out,n=24):
 z=Path(src);t=json.loads((z/'spec.json').read_text());g=t['G'];k=t['K'];j=t['i'];obs=t['ob'];D=np.array(t['D']);L=t['L'];ln=(Path(root)/'input').read_text().splitlines();H=[int(q[0])+(int(q[1])<<64)for h in t['core']for q in[ln[2+h].split()]];gs=[v for i,v in enumerate(E)if g>>i&1];F=oracle([CUT[e]for e in gs]+H,gs);O=[sum(1<<p for p in b)for b in obs];idx=np.array([next(i for i,o in enumerate(O)if o>>s&1)for s in range(1,128)]);hx=high(n)-set(CUT.values());Y=np.array(list({tuple((v&o).bit_count()for o in O)for v in hx if all(v&f for f in F)}),'i4');K=len(D);X=Y[np.argsort(-Y.sum(axis=1))[:min(len(Y),2000)]];A=[np.array([s-1 for s in range(1,128)if min(s.bit_count(),8-s.bit_count())==i])for i in range(1,5)];S=low(n);seen=set();print('true high seed columns',len(Y),'orbits',len(D),flush=True)
 for z0 in range(100):
  X=np.unique(X,axis=0);r=linprog(np.r_[-D,L],np.c_[X,-np.ones(len(X))],np.zeros(len(X)),A_eq=[np.r_[np.ones(K),0]],b_eq=[1],bounds=(0,None),method='highs');assert r.success;y=np.maximum(0,np.rint(r.x[:K]*2000000)).astype('i4');v=Y@y;goal=int(D@y);new=[];yy=y[idx];b=[a[np.argsort(-yy[a],kind='stable')]for a in A];Z=[]
  for c in S:
   ids=np.concatenate([sb[:u]for sb,u in zip(b,c)]);Z.append(np.bincount(idx[ids],minlength=K))
  Z=np.array(Z);w=Z@y;M=int(max(max(w),max(v)))
  if L*M<goal:
   Path(out).write_text(json.dumps(dict(g=g,K=k,i=j,H=list(map(str,H)),y=yy.tolist()),separators=(',',':')));print('PASS preliminary origin price',M,goal-L*M,flush=True);return
  if r.fun>=-1e-9:print('OPEN',r.fun,flush=True);return
  X=np.vstack([X,Y[np.argsort(-v)[:32]],Z[np.argsort(-w)[:12]]])
if __name__=='__main__':go(*sys.argv[1:])
