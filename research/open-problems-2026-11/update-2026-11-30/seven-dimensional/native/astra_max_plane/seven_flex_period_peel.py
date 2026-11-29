import sys,itertools,json,random,warnings
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore',message='Unrecognized options')
R=Path(__file__).parent/'certificate_examples';C={}
def load(f,rot):
 D=json.loads(f.read_text())
 T={}
 for z in D['planes']:
  a=z['normal']; aa=(*a,2-sum(a)); new=tuple(aa[p]for p in rot[:7]); T[new]=z.get('mult',z.get('multiplicity'))
 return T
def peel(js,tm,trial):
 j=sum(js);P={0:R/'first_period_n7_k140.json',1:R/'tight_cyclic_7_393_g0.json',**{i:min(R.glob('seven_round_j%03d_k*.json'%i))for i in js if i>=2}};I=list(range(8));N=Counter(load(P[js[0]],I));rng=random.Random(23*trial)
 for i in js[1:]:
  if trial:rng.shuffle(I)
  N.update(load(P[i],I))
 k=sum(json.loads(P[t].read_text())['k'] for t in js)-140;m=(363*k+j)//140;f=R/('seven_round_j%03d_k%04d.json'%(j,k))
 if f.exists():return
 norms=sorted(N);nums=np.array([N[a]for a in norms]);X=np.array([[(s>>i)&1 for i in range(7)]for s in range(1,128)]);A=(X@np.array(norms).T==1).astype('int64');b=np.ones(127,dtype='int64')*140
 P=np.vstack([A,np.ones((1,len(N)),dtype='int64')]);lo=np.array([0]*127+[363]);up=np.append(A@nums-k,363)
 res=milp(np.asarray(rng.choices(range(13),k=len(N)),dtype=float),integrality=np.ones(len(N)),bounds=Bounds(0,nums),constraints=LinearConstraint(P,lo,up),options={'time_limit':tm,'mip_rel_gap':1,'threads':1})
 if res.x is None:print('no',j,k,trial,len(N),flush=True);return
 z=nums-np.rint(res.x).astype('int64');assert min(z)>=0 and sum(z)==m and min(A@z)>=k
 f.write_text(json.dumps(dict(n=7,k=k,m=m,j=j,group='flex_period_peel',planes=[dict(normal=a,mult=int(t))for a,t in zip(norms,z)if t]),separators=(',',':'))+'\n');print('OK',j,k,js,flush=True)
if __name__=='__main__':
 for l in range(6):
  for s in sys.argv[1:]:peel([int(t)for t in s.split(':')],5,l)
