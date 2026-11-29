"""Lift precise seven-cut C6+diameter shadows at all 249 unexpanded shadow layer profiles and original 63 vertices; any yes is a realizable 6D18 system (provided the output rows decoded). All negatives use checked integer trees."""
from pathlib import Path
from itertools import combinations
from seven19_orbit_integer import solve
from seven19_orbit_proof import test
import sys,time,json,numpy as np
from collections import Counter
def make(src,prof):
 z=np.load(src);raw=z['raw'];d=z['req'].tolist();cut0=z['ex'];row=np.unpackbits(raw.view(np.uint8).reshape(-1,8),axis=1,bitorder='little');lev=np.array([min(s.bit_count(),6-s.bit_count())for s in range(1,32)]);Q=np.array([lev==s for s in (1,2,3)]);sigs=row[:,1:32]@Q.T;U,pr=json.load(open(prof));ex=np.array(z['edge']);cy=sorted(tuple(sorted((i,(i+1)%7)))for i in range(7));X=np.array([[s>>i&1 for i in range(7)]for s in range(64)]);feat=[row[:,1:]];d0=[]
 for i,j in cy:
  blk=[{i,j}]+[{a}for a in range(7)if a not in(i,j)];ind={a:q for q,t in enumerate(blk)for a in t};F=list(combinations(range(6),2));G={tuple(sorted((ind[a],ind[b])))for a,b in cy if (a,b)!=(i,j)};g={i:{j for j in range(6)if tuple(sorted((i,j)))in G}for i in range(6)};ch={v for v in F if v not in G};dia={v for v in ch if not g[v[0]]&g[v[1]]};f=(X[:,i]==X[:,j]);fixed=np.array([((X[:,min(blk[a])]^X[:,min(blk[b])])&f)for a,b in F]);bits0=np.packbits(fixed.astype('uint8'),axis=1,bitorder='little').copy().view('<u8').reshape(-1);fold=int(np.packbits(f.astype('uint8'),bitorder='little').view('<u8')[0]);rr=np.r_[raw,np.uint64(sum(1<<(k+1)for k,e in enumerate(cut0)if e))];si=np.array([q in ch for q in F]);di=np.array([q in dia for q in F]);top=(rr[:,None]&np.uint64(fold))==bits0;ww=np.stack([top[:,si].any(axis=1),top.sum(axis=1)+top[:,di].any(axis=1)],axis=1).astype(np.int16);feat.append(ww[:-1]);d0+=([1,2]-ww[-1]).tolist()
 F=np.c_[*feat];D=d+d0;ix={tuple(v):j for j,v in enumerate(U)};G=np.array([ix[tuple(q)]for q in sigs]);opt={str(j):F[G==j].astype(int).tolist()for j in range(len(U))};return {'target':D,'options':opt,'profiles':pr,'layers':(lev-1).tolist()},G,raw
if __name__=='__main__':
 src,pro,dr=sys.argv[1:4];sec=float(sys.argv[4]);dr=Path(dr);dr.mkdir(exist_ok=True,parents=True);J,G,R=make(src,pro);rr=Counter()
 for k in range(len(J['profiles'])):
  f=dr/f'case{k:04d}.json'
  if f.exists()and json.load(open(f))['st']in ('yes','NO'):continue
  z=solve(J,k,time.monotonic()+sec);f.write_text(json.dumps(z,separators=(',',':')));rr[z['st']]+=1
  if z['st']=='yes':
   a=np.concatenate([np.flatnonzero(G==i)for i,n in J['profiles'][k][1]]);p=[str(R[a[j]])for j,c in z['wit']for _ in range(c)];assert len(p)==10;print('NATIVE MASK YES',k,p,flush=True);(dr/'witness.json').write_text(json.dumps(p));break
  if k%40==0:print(k,dict(rr),flush=True)
 print('RESULT',dict(rr),flush=True)
