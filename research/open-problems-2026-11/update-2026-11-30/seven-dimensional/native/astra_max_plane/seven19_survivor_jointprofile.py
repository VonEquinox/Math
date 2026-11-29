"""Joint contingency bound for the original 14 Walsh-frequency slots and the fourteen prescribed four-dimensional true trace roles. Fix y and maximize total score over a bipartite matching (integer upper used via explicit matching dual or two much smaller upper envelopes). An uncovered frequency is explicitly retained."""
from pathlib import Path
import numpy as np,itertools,json,sys,time,os
from scipy.optimize import linear_sum_assignment
from seven19_survivor_conflicts import dt
def run(ty,dr,caseq=None):
 r=Path(dr);M=np.memmap(r/f'{ty}16.bin',dtype=dt,mode='r');L=np.load(r/'T13.npy');P0=r/f'{ty}-T13-prices';todo=json.loads((P0/'relaxed').read_text())if caseq is None else json.loads(Path(caseq).read_text());Y=np.array([json.load(open(f))for f in sorted(P0.glob('y*.json'))],dtype=np.int32);S=np.arange(1,128,dtype=np.int32);lay=np.array([min(s.bit_count(),8-s.bit_count())-1 for s in range(1,128)]);G=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];D=np.r_[7-sum((S>>i^S>>j)&1 for i,j in G),[3]*5,[4]*10].astype(np.int32);Tabs=[tuple(map(int,l.split()[:4]))for l in(r.parent/'base/walsh-q').read_text().splitlines()];tabid={s:i for i,s in enumerate(Tabs)};pr=[[(int(x.split(':')[0]),int(x.split(':')[1]))for x in a.split('|')[1].split()]for a in(r.parent/'p5').read_text().splitlines()];W=[np.array([i for i,n in c for v in range(n)],dtype=np.int32)for c in pr];assert all(len(q)==14 for q in W)and len(W)==6414;patt=[]
 for P,q in zip(pr,W):
  a=np.array([j for j,n in P],dtype=np.int32);m=np.array([n for j,n in P],dtype=np.int16);patt.append((a,m))
 cc=r/f'{ty}-T13-assignprice.npz';cached=np.load(cc)if cc.exists()else None
 if cached is not None:Y=cached['w'];Tcache=cached['t'];Mc=cached['m'];rv=cached['r'];inv0={int(u):i for i,u in enumerate(rv)}
 out=r/f'{ty}-T13-contingency';out.mkdir(exist_ok=True);rnd=np.random.default_rng(275)
 for c in todo:
  dest=out/f'{c}.json'
  if dest.exists():continue
  h,occ=np.unique(L[c],return_counts=True);include=np.where(np.isin(M['base'],h))[0];A=M[include];d={v:j for j,v in enumerate(h)};gg=np.array([d[v]for v in A['base']],dtype=int);cu=np.repeat(np.arange(len(h)),occ);x=np.unpackbits(A['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:].astype(np.int16);sums=np.stack([x[:,lay==k].sum(axis=1)for k in range(4)],axis=1);sig=np.array([tabid[tuple(z)]for z in sums],dtype=np.int32);F=np.c_[x,(A['flag'][:,None]>>np.arange(15))&1].astype(np.int16);nr=len(Tabs);allow=np.zeros((nr,len(h)),dtype=bool);allow[sig,gg]=True;P=[];den=[]
  for j,(p,m)in enumerate(patt):
   zz=allow[p];u=zz.any(axis=1)
   if not np.all(u)or not np.all(zz.any(axis=0)):continue
   a,b=linear_sum_assignment(allow[W[j]][:,cu],maximize=True)
   if len(a)==14 and np.all(allow[W[j]][a,cu[b]]):P.append(j)
  P0n=len(P);T=Y@D;ng=np.stack([np.max(F[gg==j],axis=0)for j in range(len(h))])
  # Counterfactually pool all original signatures first to rank useful prices by proximity. Exact per-slot maxima computed below, no pruning from this score.
  res=[];Tx=-np.inf; pool=Y
  if cached is not None:res=(Tcache-Mc[:,[inv0[int(v)]for v in L[c]]].sum(axis=1)).tolist()
  else:
   for kk in range(0,len(Y),20):
    val=F@Y[kk:kk+20].T;mz=np.stack([val[gg==j].max(axis=0)for j in range(len(h))]);res.extend((T[kk:kk+20]-occ@mz).tolist())
  old=P.copy();used=[]
  for yi in np.argsort(-np.array(res))[:90]:
   if not P:break
   y=Y[yi];val=F@y;mx=np.full((nr,len(h)),-100000000,dtype=np.int32);np.maximum.at(mx,(sig,gg),val);rhs=int(T[yi]);stay=[]
   for k in P:
    a,m=patt[k];b=mx[a];up=min(int(m@b.max(axis=1).astype(np.int64)),int(occ@b.max(axis=0).astype(np.int64)))
    if up>=rhs:
     w=mx[W[k]][:,cu];i,j=linear_sum_assignment(w,maximize=True);up=int(w[i,j].astype(np.int64).sum())
    if up>=rhs:stay.append(k)
   if len(stay)<len(P):used.append([int(yi),len(P)-len(stay)]);P=stay
  d0=dict(template=int(c),hall_pass=P0n,remaining=P,prices=used);dest.write_text(json.dumps(d0,separators=(',',':')));print(ty,'template',c,'native options',len(A),'compatible src profiles',P0n,'remaining strict',len(P),'prices',len(used),flush=True)
if __name__=='__main__':run(*sys.argv[1:])
