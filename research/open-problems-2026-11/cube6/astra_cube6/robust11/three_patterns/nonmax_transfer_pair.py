"""Constructive group lifting allowing proper 5D subtraces, not just extending exact affine bases. Every output witness is independently evaluated on native 64 vertices."""
from pathlib import Path
from itertools import permutations
from collections import Counter
from functools import cache
import numpy as np,json,sys
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
P=Path(__file__).resolve().parent;root=P.parents[2];V=list(range(1,64));sg=np.array([[(s>>i)&1 for i in range(6)]for s in V],int);mul=np.array([(0,10,2,1)[min(s.bit_count(),7-s.bit_count())]for s in V],int)
sh=set()
for row in (root/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
 d,*c,mask=map(int,row.split());sh.add((d,tuple(sorted(c+[2*d-sum(c)]))))
assert len(sh)==243
A=[];rr=[];cost=[]
for d,z in sorted(sh):
 l=60-int(mul@(sg@z[:6]==d))
 if l>25:continue
 arr=sorted(set(permutations(z)));cc=np.array(arr)[:,:6];M=(sg@cc.T==d);A.append(M);rr.extend((d,z[:6])for z in arr);cost.extend([l]*len(arr))
A=np.hstack(A).astype(int);cost=np.array(cost);lm=(np.left_shift(np.int64(1),np.arange(31))@A[:31]);full=(1<<31)-1;print('246? all allowed actual columns',A.shape[1],flush=True)
B=json.loads((P/'five-bases-for-lift.json').read_text());secs=float(sys.argv[1])if len(sys.argv)>1 else 1
for ix,base in enumerate(B):
 for pole in range(6):
  loc=[]
  for d,z,m in base:
   z=z+[2*d-sum(z)];z=z[:pole]+z[pole+1:];w=sg[:31,:5]@z==d;mask=sum(1<<j for j in np.flatnonzero(w));loc.append((mask,m))
  cov=np.array([sum(m for u,m in loc if u>>s&1)for s in range(31)]);assert np.min(cov)>=11;tight=sum(1<<j for j in np.flatnonzero(cov==11));gs=[];idx=[];uniq=[]
  for j,(m,k)in enumerate(loc):
   can=np.flatnonzero(((lm&(full^m))==0)&((lm&(m&tight))==(m&tight)));can=can[lm[can]!=0]
   if not len(can):break
   gs+=list(can);idx+=[j]*len(can);uniq.append(k)
  if len(uniq)<len(loc):continue
  js=np.array(gs);gr=np.eye(len(loc),dtype=int)[idx].T;H0=np.vstack([A[:,js],gr])
  for i in range(5):
   qi=31+(1<<i);assert V[qi]==32+(1<<i)
   L=np.r_[[11]*31+[10]*32,uniq,0];L[qi]=0
   U=np.r_[[26]*63,uniq,23];U[qi]=5;H=np.vstack([H0,cost[js]+2*A[qi,js]])
   r=milp(np.zeros(len(js)),integrality=np.ones(len(js)),bounds=Bounds(0,np.array(uniq)[idx]),constraints=LinearConstraint(csc_matrix(H),L,U),options={'time_limit':secs})
   print(ix,pole,i,len(js),r.status,r.x is not None,flush=True)
   if r.x is None:continue
   x=np.rint(r.x).astype(int);assert (H@x>=L).all()and(H@x<=U).all();rows=[(1,[0,0,0,0,0,1])]+[rr[j]for j,v in zip(js,x)for _ in range(v)]
   Q=V[qi];N=[sum(sum(c[i]for i in range(6)if s>>i&1)==d for d,c in rows)for s in range(64)]
   assert len(rows)==27 and N[0]==0 and min(N[s]for s in range(1,64)if s!=Q)>=11
   print('TRUE',Q,N[Q],Counter(N),flush=True);(P/'pair-hole-27-witness.json').write_text(json.dumps(dict(hole=Q,rows=rows,hits=N)));quit()
