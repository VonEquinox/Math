"""Use the independently verified native orientation atlas of a profile in the *different* exact label-reveal tree of seven19_native_chain.cpp. Folding coordinates, original point bits and each retained upper bound are exact. A cap-open log is never taken as a theorem."""
from pathlib import Path
import numpy as np,sys,json,os
from itertools import permutations,combinations
from seven19_modular_cg import MCG
from seven19_bulk_orbit_prices import get
from seven19_layers import signatures
from functools import cache,lru_cache
@cache
def phase_data(tab):return signatures(),[tuple(map(int,s.split()[:4]))for s in Path(tab).read_text().splitlines()],np.array([[(s>>j)&1 for j in range(8)]for s in range(1,128)],dtype=np.int16)
@cache
def words(mult):return np.array(sorted(set(permutations(tuple(i for i,m in enumerate(mult)for j in range(m))))),dtype=np.int8)
@lru_cache(maxsize=9)
def contains(i,tab,keep=None):
 A,rows,x=phase_data(tab);d0={};ngeom=0;allow=None if keep is None else set(keep)
 for d,*v in A[rows[i]]:
  types=sorted(set(v));a=np.array(types,dtype=np.int16)[words(tuple(v.count(t)for t in types))];p=np.packbits(a@x.T==d,axis=1,bitorder='little')
  for b,t in zip(p,a):
   k=b.tobytes()
   if allow is not None and k not in allow:continue
   assert k not in d0;d0[k]=(d,*map(int,t))
 return d0
def make(j,ii,order,out,tab,mcut=None,ids=None,multi=False):
 J=get(j);k=(ids if ids is not None else json.loads((Path(j).parent/'ids').read_text())).index(ii);M=MCG(J,k);assert len(J['layers'])==127
 if mcut:
  for tr in json.load(open(mcut)):assert M.add(tr)
 A,d=M.mat();
 if os.environ.get('SEVEN_MARKED_FOUR_CATALOG'):
  from seven19_fourcut_prices import targets
  cf,cd=targets(J,k,os.environ['SEVEN_MARKED_FOUR_CATALOG']);A=np.r_[A,cf];d=np.r_[d,cd];
 if os.environ.get('SEVEN_ALL_FOUR_GAIN'):
  from seven19_four_frontier_features import constraints
  ct,cd=constraints(J,k,int(os.environ['SEVEN_ALL_FOUR_GAIN']));A=np.r_[A,ct];d=np.r_[d,cd];
  # Repeat exact grouped marginal caps with the stronger projection rows. Negative upper room is already a certificate, not merely cap-open.
  for _ in range(3):
   if any(not np.any(M.U[idx])for idx in M.gg0):raise ValueError('certified joint 4D quotient capacity failure')
   mx=np.stack([A[:,idx[M.U[idx]>0]].max(axis=1)for idx in M.gg0],axis=1);room=mx@M.Q-d
   if min(room)<0:raise ValueError('certified joint 4D quotient capacity failure')
   old=M.U.copy()
   for mr,co,rem in zip(mx,A,room):
    z=mr[M.gg]-co;M.U=np.minimum(M.U,np.where(z>0,rem//np.maximum(1,z),200))
   if np.array_equal(old,M.U):break
 W=np.concatenate([J['options'][str(i)]for i,n in M.pr]);cap=M.U;B=cov=W[:,:127];bs=np.packbits(B,axis=1,bitorder='little');R=[];sizes=[];allowed=cap>0
 for g,(idx,qt)in enumerate(M.pr):
  hh=tuple(sorted(set(b.tobytes()for b in bs[M.sl[g]:M.sl[g+1]])))if multi else None;hd=contains(idx,tab,hh);sizes.append((idx,qt,len(hd)))
  if not multi:assert len({(r[0],*sorted(r[1:]))for r in hd.values()})==1,'fixed type quota requires one unordered normal'
  for c in range(M.sl[g],M.sl[g+1]):R.append(hd[bs[c].tobytes()])
 # Optional nonredundant joint prices: constant shifts per type eliminate all rows that are automatically satisfied. Negative entries and large scales are not needed in this profile.
 sub=A[:,allowed];gg=M.gg[allowed];q=M.Q;sets=[np.where(gg==j)[0]for j in range(len(q))];Z={};mm=np.stack([sub[:,sv].min(axis=1)for sv in sets],axis=1)
 for j in range(len(d)):
  r=int(d[j]-mm[j]@q)
  if r<=0:continue
  w=sub[j].astype(np.int16)-mm[j,gg];dv=int(np.gcd.reduce(w));assert dv>0;r=(r+dv-1)//dv;w=np.minimum(w//dv,r);t=w.tobytes();Z[t]=max(r,Z.get(t,0))
 K=[np.frombuffer(v,dtype=np.int16)for v in Z];targets=list(Z.values());DS=np.array(J['target'][:127]);rids=np.where(allowed)[0]
 if str(out).endswith('.bin'):
  dt=np.dtype([('data','<i4',(12,)),('mask','<u8',(2,)),('W','<i2',(len(K),))]);V=np.empty(len(rids),dtype=dt);V['data']=np.c_[rids,cap[rids],gg,np.array(R)[rids]];V['mask']=bs[rids].copy().view('<u8');V['W']=np.column_stack(K);head=[J['graph'],sum(q),len(rids),len(K),len(q),*map(int,order),*DS,*targets,*q];
  with Path(out).open('wb')as f:np.asarray(head,dtype='<i4').tofile(f);V.tofile(f)
 else:
  with Path(out).open('w')as f:
   def s(t):print(*t,file=f)
   s((J['graph'],sum(q),len(rids),len(K),len(q)));s(map(int,order));s(DS);s(targets);s(q)
   for i,id in enumerate(rids):
    mask=int.from_bytes(bs[id].tobytes(),'little');s([id,cap[id],gg[i],*R[id],mask%(1<<64),mask>>64,*[a[i]for a in K]])
 print('packed chain',ii,order,len(rids),len(K),'stage zero shapes',sizes,flush=True)
if __name__=='__main__':make(sys.argv[1],int(sys.argv[2]),sys.argv[3],sys.argv[4],sys.argv[5],sys.argv[6]if len(sys.argv)>6 else None)
