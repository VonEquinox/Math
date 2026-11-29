"""Search, never certify nonexistence, by generating feasible integer counts in the rigorous aggregate problem followed by selecting actual orientations. A reported YES is independently checked on 127 original points. Finite failure is not a NO."""
from pathlib import Path
import numpy as np,json,sys,os,time
from seven19_high_quotient_light import Geo
from seven19_distance_fold_group import make
from seven19_orbit_integer import solve
from scipy.optimize import milp,LinearConstraint,Bounds
from itertools import combinations
from collections import Counter
def run(src,pp,side,dir,end):
 g=int(Path(src).stem[1:]);geo=Geo(src);geoJ,good=make(pp,side);A0=np.asarray(geoJ['options']['0']);r=np.random.default_rng(691+g);start=time.monotonic();z=np.load(src);a=np.unpackbits(z['bits'],axis=1,bitorder='little')[:,1:];v=z['v'];E=[e for j,e in enumerate(combinations(range(8),2))if g>>j&1];cnt=Counter();seen=set();T=int(z['remainder']);assert np.array_equal(geo.F,np.load(pp)['F'])
 while time.monotonic()<start+end:
  order=r.permutation(len(good));J={**geoJ,'options':{'0':A0[order].tolist()}};zz=solve(J,0,time.monotonic()+2);cnt['agg-'+zz['st']]+=1
  if zz['st']!='yes':continue
  op=tuple(sorted((int(good[order[i]]),int(q))for i,q in zz['wit']))
  if op in seen:continue
  seen.add(op);ns=[len(geo.inds[i])for i,q in op];idx=np.concatenate([geo.inds[i]for i,q in op]);qi=np.array([q for i,q in op]);cc=np.repeat(np.eye(len(qi)),ns,axis=1);B=np.r_[cc,a[idx].T];l=np.r_[qi,z['req']];u=np.r_[qi,np.full(127,np.inf)];ty=milp(c=np.zeros(len(idx)),integrality=np.ones(len(idx)),bounds=Bounds(0,np.repeat(qi,ns)),constraints=LinearConstraint(B,l,u),options={'threads':1,'time_limit':1.1});cnt['n'+str(ty.status)]+=1
  if ty.x is not None:
   x=np.rint(ty.x).astype(int);assert np.array_equal(cc@x,qi)and min(a[idx].T@x-z['req'])>=0;S=[[1,*[int(j in e)for j in range(8)]]for e in E]+[v[i].tolist()for i,q in zip(idx,x)for _ in range(q)];heights=[sum(sum(aa[i]for i in range(8)if s>>i&1)==d for d,*aa in S)for s in range(1,128)];assert len(S)==19 and min(heights)>=7;dst=Path(__file__).parent/'certificate_examples'/f'seven7_native_19_{g}.json';dst.write_text(json.dumps(S)+'\n');print('NATIVE YES',g,Counter(heights),flush=True);return
  if len(seen)%20==0:print(len(seen),dict(cnt),flush=True)
 print('done',g,len(seen),dict(cnt),flush=True)
if __name__=='__main__':run(*sys.argv[1:5],float(sys.argv[5]))
