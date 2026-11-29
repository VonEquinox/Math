"""Project the ten sheet choices onto their five-dimensional trace (identical native trace grouped once). A family of finite exact outer prices bounds the maximum realizable supply of each trace; no common extension need be assumed across prices. Extra rows yield a conservative relaxation with far fewer integer variables."""
from six18_c7_shadow_typed import make
from five17_no_single_lift_replay import D as plist
from seven19_orbit_integer import solve
from seven19_orbit_proof import test
from pathlib import Path
import numpy as np,json,gzip,sys,time
from itertools import permutations
from collections import Counter
def pricegeom(src,pro):
 J,typ,raw=make(src,pro);z=np.load(src);d=z['req'];outside=d[31:];B=np.unpackbits(raw.view(np.uint8).reshape(-1,8),axis=1,bitorder='little').astype(np.int16);unique,inv=np.unique(raw%np.uint64(1<<32),return_inverse=True);grp=[np.flatnonzero(inv==j)for j in range(len(unique))];S=np.array([i[0]for i in grp]);g=typ[S];orig=np.vstack([np.array(J['options'][str(j)])for j in sorted(set(typ))]);orig=orig[np.argsort(np.concatenate([np.flatnonzero(typ==j)for j in sorted(set(typ))]))];q0=np.stack([orig[v].max(axis=0)for v in grp]);# Independent outer requirement prices classes and scale exactly before storing, keep strongest duplicates.
 mm=np.array([np.array([sum(1<<p[i]for i in range(5)if s>>i&1)for s in range(32)])for p in permutations(range(5))]);W0=np.array(json.load(gzip.open(plist,'rt')));w=np.round(16*W0/W0.max(axis=1,keepdims=True)).astype(np.int16);W=np.unique(w[:,mm].reshape(-1,32),axis=0);rng=np.random.default_rng(8726);rng.shuffle(W);rhs=[];fs=[];ov=B[:,32:];ids=np.argsort(inv);starts=np.r_[0,np.cumsum([len(t)for t in grp])[:-1]];OV=ov[ids];tab={}
 for j in range(0,len(W),60):
  price=W[j:j+60];cc=OV@price.T;cc=np.maximum.reduceat(cc,starts,axis=0).astype(np.int32);rr=price@outside
  for v,b in zip(cc.T,rr):
   mn=int(v.min());v=v-mn;b=int(b)-10*mn
   if b<=0:continue
   k=v.astype(np.int16).tobytes()
   if k not in tab or tab[k][1]<b:tab[k]=(v,b)
 # retain first-order usually tight separation; all removed inequalities only relax problem
 for v,b in sorted(tab.values(),key=lambda t:(10*int(max(t[0]))-t[1],t[1]))[:430]:
  fs.append(v);rhs.append(b)
 F=np.column_stack([q0,*fs]);Gnew=J.copy();Gnew['options']={str(i):F[g==i].tolist()for i in range(len(J['options']))};Gnew['target']=J['target']+rhs;print('projected raw choices',len(raw),len(unique),'exact prices',len(W),len(tab),'kept',len(fs),flush=True);return Gnew
if __name__=='__main__':
 src,pro,rt=sys.argv[1:4];sec=float(sys.argv[4]);dr=Path(rt);out=dr/'shadows';out.mkdir(exist_ok=True,parents=True);J=pricegeom(src,pro);RR=Counter()
 for k in range(len(J['profiles'])):
  ct=json.load(open(dr/f'case{k:04d}.json'))
  if ct['st']=='NO':continue
  f=out/f'case{k:04d}.json'
  if f.exists()and json.load(open(f))['st']=='NO':continue
  z=solve(J,k,time.monotonic()+sec);f.write_text(json.dumps(z,separators=(',',':')));RR[z['st']]+=1;print(k,z['st'],z.get('nodes'),flush=True)
 print('RUN',RR,flush=True)
