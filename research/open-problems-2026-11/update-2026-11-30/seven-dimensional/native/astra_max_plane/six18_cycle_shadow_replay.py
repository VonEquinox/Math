"""Cold proof that a hypothetical actual 6D18/7 with true cut graph exactly C7 has at least 8 true cuts after contracting any of its 7 edges. Complete candidate geometry regenerated, nonnegative 63-point prices checked, 249 profile trees and remaining raw point/Walsh spectra re-evaluated. No LP used. Use a fresh work dir; --pack extracts already-complete generation trees."""
from pathlib import Path
from itertools import combinations
from scipy import sparse  # no optimizer
from six18_shadow_layers import build,profiles,P
from six18_c7_shadow_typed import make
from six18_shadow_mod_input import go
from seven19_orbit_proof import test
import json,gzip,numpy as np,sys,subprocess
C=P/'certificate_examples'/'six18_C7_shadow_prices.json.gz'
def pack(src):
 src=Path(src);Q={}
 for z in ('b03_0','b03_2','b25_None'):
  srcf=src/(z+'.npz');r=np.load(srcf);grp=src/z;L=[json.load(open(grp/f'case{k:04d}.json'))for k in range(249)];Q[z]=[r['weights'].tolist(),[x['tree']if x['st']=='NO'else None for x in L]]
 with gzip.open(C,'wt',compresslevel=9)as f:json.dump(Q,f,separators=(',',':'))
def run(dr):
 dr=Path(dr);dr.mkdir(exist_ok=True,parents=True);assert not any(dr.iterdir()),'use empty workspace';Q0=json.load(gzip.open(C,'rt'));raw,B,H=build();U,pr=profiles(H,7);assert len(pr)==249;pr0=dr/'prof.json';pr0.write_text(json.dumps([[list(map(int,v))for v in U],pr]));exe=dr/'mod';subprocess.run(['c++','-O3','-std=c++17',P/'six18_shadow_mod.cpp','-o',exe],check=True);N=np.array([[s>>i&1 for i in range(7)]for s in range(64)],dtype=np.int16);cy=[(i,(i+1)%7)for i in range(7)];base=np.sum([(N[:,i]^N[:,j])for i,j in cy],axis=0);obs=[]
 for z,ef,k in [('b03_0',(0,3),0),('b03_2',(0,3),2),('b25_None',(2,5),None)]:
  pp,tr=Q0[z];df=dr/z;df.mkdir();b0=N[:32,ef[0]]^N[:32,ef[1]];s=N[:32,[i for i in ef if i<5]].sum(axis=1);off=np.zeros(32,dtype=bool)if k is None else s==k;h=np.r_[b0,off][1:];R=np.maximum(0,7-base[1:]-h);idx=np.arange(len(B))
  for price in pp:
   y=np.array(price,dtype=np.int64);assert y.min()>=0 and sum(map(int,y))*17<2**62;v=B[idx,1:]@y;gap=int(R@y);mx=int(v.max());idx=idx[v>=gap-9*mx]
   if not len(idx):break
  if not len(idx):print(z,'all 226837 upper masks priced out',flush=True);obs.append((0,0,0));continue
  sf=df/'data.npz';np.savez(sf,raw=raw[idx],req=R,ex=h,edge=ef);J,_,_=make(sf,pr0);nn=0;left=[]
  for i,t in enumerate(tr):
   if t is None:left.append(i);(df/f'case{i:04d}.json').write_text('{"st":"open"}')
   else:nn+=test(J,i,t);(df/f'case{i:04d}.json').write_text('{"st":"NO"}')
  wt=df/'walsh';wt.mkdir();inp=df/'params'
  with inp.open('w')as f:go(sf,pr0,df,f)
  with inp.open()as f:out=subprocess.check_output([exe,wt],stdin=f,text=True)
  A=[list(map(int,l.split()))for l in out.splitlines()];assert [k for k,*v in A]==left and all(n==0 for k,u,v,w,n in A);tn=sum(o[1]for o in A);print(z,'left rows',len(idx),'integer tree passes',len(tr)-len(left),nn,'Walsh cases',len(left),'mod3 prefix probes',tn,'no survivors',flush=True);obs.append((len(tr)-len(left),len(left),tn))
 print('PASS: C7 exact-genuine seven cuts in six dimensions forces at least eight genuine cuts in all seven 5D folds',obs,flush=True)
if __name__=='__main__':
 if sys.argv[1]=='--pack':pack(sys.argv[2])
 else:run(sys.argv[1])
