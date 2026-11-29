"""Final integral designation of all nine matching-generated original rows. Relaxes only the five remaining rows; any nonnegative integer price now subtracts actual contributions of three exact physical triples instead of their independent suprema."""
from seven19_matching_hull import init
from pathlib import Path
import numpy as np,sys,json,time,hashlib,itertools

def run(ty,dr,cc='-',du='2',extra='0'):
 r=Path(dr);g,mode=1,-3;D,W,cs,cent,cnt,ora,ft,cf=init(ty,dr,mode,g);N=len(D);C=json.loads((r/f'{ty}-back-g1-m-3'/'left').read_text())if cc=='-'else list(map(int,cc.split(',')));C=sorted(set(C)&set(cent));Y={};direct=r/f'{ty}-triple-leaf';direct.mkdir(exist_ok=True)
 for d in ['back-g1-m-3','back2-g1-m-3','back-g0-m-1','back-g1-m-1','back-g1-m0','back-g1-m1','triple-leaf']:
  for f in sorted((r/f'{ty}-{d}').glob('y*.json')):
   w=np.array(json.loads(f.read_text()),dtype='i');Y[w.tobytes()]=w
 if int(extra):
  for f in sorted((r/f'{ty}-T13-prices').glob('y*.json'))[::int(extra)]:
   y=np.zeros(N,dtype='i');y[:142]=json.loads(f.read_text());Y[y.tobytes()]=y
 # All singleton exact constraints (for these, use an upper1 for every remaining row, even if the genuine class cannot hit a particular requested trigger). This is distinct from assuming real attainment.
 V=[]
 for i in range(142):
  y=np.zeros(N,dtype='i');y[i]=1;V.append((int(D[i]-5),[w[:,i].astype(np.int32)for w in W]));
 for ii,y in enumerate(Y.values()):
  b,s=ora(y);z=int(y@D)-sum(v*q for v,q in zip(b,cnt));sl=[np.asarray(w@y,dtype=np.int32)for w in W];V.append((z,sl))
  if (ii+1)%100==0:print('support',ii+1,'of',len(Y),flush=True)
 def score(p):
  z,(a,c,b)=p;return (z-c[C].mean()-a.mean()-b.mean())/(1.+a.std()+b.std()+c[C].std())
 V.sort(key=score,reverse=True);print('price size',len(V),'all centers',C,flush=True);st={};tot=0;bcount=len(W[2]);goal=int(du)
 for j in C:
  ok=np.ones((len(W[0]),len(W[2])),dtype=bool);I=J=None
  for z,(a,c,b)in V:
   need=z-c[j];
   if I is None:
    ok&=a[:,None]+b[None,:]>=need;nn=ok.sum()
    if nn<50000:I,J=np.where(ok)
   else:
    ac=a[I]+b[J]>=need;I=I[ac];J=J[ac]
   if I is not None and len(I)==0:break
  if I is None:I,J=np.where(ok)
  st[j]=len(I);tot+=len(I)
  if len(I)<=max(200000,goal):np.save(direct/f'live{j}.npy',(I.astype(np.int32)*bcount+J.astype(np.int32)))
  print('exact full triple pruning',j,len(I),'of',len(W[0])*len(W[2]),'active group0 anchors',np.unique(I).size,flush=True)
 (direct/'preliminary.json').write_text(json.dumps(st));print('remaining',tot,'in',len(C),'centers',flush=True)
if __name__=='__main__':run(*sys.argv[1:])
