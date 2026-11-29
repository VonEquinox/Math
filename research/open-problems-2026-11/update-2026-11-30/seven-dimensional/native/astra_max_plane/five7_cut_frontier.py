"""Native 31-point search for 5D k=7 fixed cut budget. Negative numerical results remain non-results, lower certificate for c=1 purely highest parity. Each positive record stores integer hyperplane equations."""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import numpy as np,json,sys
P=Path(__file__).parent;F=range(1,32);Y=np.array([[(s>>i)&1 for i in range(6)]for s in F]);Z=Path(__file__).parent.parent/'astra_clifton4/real_orbits5.tsv'
def gen():
 N={}
 for line in Z.read_text().splitlines():
  d,*m=map(int,line.split());a=m[:-1];aug=tuple(sorted(a+[2*d-sum(a)]));N[d,aug]=1
 N[(2,(0,0,0,1,1,2))]=1
 A=[];H=[];C=[]
 for (d,c)in N:
  for v in sorted(set(permutations(c))):
   a=Y@v==d;A.append(a);C.append(sum(a)==16);H.append((d,*v))
 return np.array(A,dtype=int),np.array(C,dtype=int),H
def make(m,cs,sec):
 from scipy.optimize import milp,Bounds,LinearConstraint
 from scipy.sparse import csc_matrix
 A,C,H=gen();hf=np.array([1 if s.bit_count()%2==0 else -1 for s in F]);sw=A@hf
 print('cardinal / top parity classes', {k:sorted(set(sw[A.sum(axis=1)==k].tolist()))for k in [9,10,12,16]},flush=True);assert set(sw[A.sum(axis=1)==12])=={0}and set(sw[A.sum(axis=1)==10])=={10,-10}and not any(A.sum(axis=1)==9)
 for c in cs:
  u=12*m+4*c-217;ix=np.flatnonzero((C==1)|((12-A.sum(axis=1))<=u))
  # Start only dense/one paid row and canonical cuts C2 representative. Two-edge cut graphs disjoint, adjacent, or doubled. Do not use failure as a proof.
  cuts=np.where(C)[0];E=[tuple(i for i,q in enumerate(H[j][1:])if q)for j in cuts];tests=[None]
  if c==2:tests=[[(0,1),(0,1)],[(0,1),(0,2)],[(0,1),(2,3)]]
  for ed in tests:
   if ed is not None:
    fix=[cuts[E.index(z)]for z in ed];ii=ix[C[ix]==0];r=7-A[fix].sum(axis=0);sub=A[ii];D=np.vstack([sub.T,np.ones(len(ii))]);lo=np.r_[r,m-c];hi=np.r_[np.full(31,np.inf),m-c]
   else:
    ii=ix;fix=[];sub=A[ii];D=np.vstack([sub.T,np.ones(len(ii)),C[ii]]);lo=np.r_[[7]*31,m,c];hi=np.r_[np.full(31,np.inf),m,c]
   z=milp(np.zeros(len(ii)),integrality=np.ones(len(ii)),bounds=Bounds(0,m),constraints=LinearConstraint(csc_matrix(D),lo,hi),options={'time_limit':sec,'threads':1,'mip_rel_gap':0})
   if z.x is not None:
    v=np.rint(z.x).astype(int);ids=fix+[int(h)for h,b in zip(ii,v)for _ in range(b)];assert len(ids)==m and C[ids].sum()==c and min(A[ids].sum(axis=0))>=7
    out=P/'certificate_examples'/f'five7_m{m}_c{c}.json';out.write_text(json.dumps([H[j]for j in ids],separators=(',',':'))+'\n');print('YES',m,c,ed,flush=True);return
   print('open',m,c,ed,flush=True)
if __name__=='__main__':make(int(sys.argv[1]),map(int,sys.argv[3:]),float(sys.argv[2]))
