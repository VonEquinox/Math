"""Intersect real 3D section-feasible anchored nine-row backbones with the best stored exact full-incidence capacities (never infer NO from a missing price). Every cached extremal payoff is an exploratory optimization; the cold C++ checker independently repeats those used in the final cover."""
from pathlib import Path
import numpy as np,sys,json,hashlib
from seven19_matching_hull import init

def run(ty,dr):
 r=Path(dr);t=r/f'{ty}-triple-leaf';cache=r/f'{ty}-back-native-support';pack=t/'triples.npz'
 if not pack.exists():
  d,w,*_=init(ty,dr,-3,1);np.savez_compressed(pack,d=d,a=w[0],b=w[1],c=w[2]);del w,_
 P=np.load(pack);D=P['d'];W=[P[q].astype(np.int32)for q in 'abc'];C=sorted(int(f.stem[5:])for f in t.glob('local*.i32'));A=[np.fromfile(t/f'local{j}.i32',dtype=np.int32)for j in C];b=len(W[2]);allz=np.concatenate(A);aaa=allz//b;ccc=allz%b;jjj=np.concatenate([np.repeat(j,len(a))for a,j in zip(A,C)]);X=W[0][aaa]+W[1][jjj]+W[2][ccc];cid=np.empty((len(X),0));cost=[];yy=[];z=[];T=[];inputs=[];qq=set()
 for d in ['back-g1-m-3','back2-g1-m-3','back-g0-m-1','back-g1-m-1','back-g1-m0','back-g1-m1','triple-leaf']:
  for f in (r/f'{ty}-{d}').glob('y*.json'):
   y=np.array(json.loads(f.read_text()),dtype='i');key=hashlib.sha256(y.astype('<i4').tobytes()).hexdigest();p=cache/key
   if key in qq or not p.exists():continue
   qq.add(key);paid=json.loads(p.read_text());tar=int(y@D)-4*paid[0][0]-max(v for v,i in paid);yy.append(y);z.append(tar);inputs.append((d,f.name));
 ids=np.arange(len(X));s0=len(ids);used=[]
 # calculate only the still-open raw backbones; cap integer width guaranteed by weights summed to about two million in the discovery LP.
 for j,(y,tar)in enumerate(zip(yy,z)):
  val=X[ids]@y;ok=val>=tar
  if not all(ok):used.append((inputs[j],int((~ok).sum())));ids=ids[ok]
  if not len(ids):break
 for j in C:
  z0=allz[ids[jjj[ids]==j]];z0.tofile(t/f'priceandlocal{j}.i32');print('local5 + exact full point price',j,len(z0),'of',len(A[C.index(j)]),flush=True)
 print('real integer candidate tails',len(ids),'from',s0,'cached prices',len(yy),'used',len(used),flush=True);(t/'usedlocal.json').write_text(json.dumps(used));
if __name__=='__main__':run(*sys.argv[1:])
