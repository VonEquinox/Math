from verify_original_joint_separation import *
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
def main(m,full=False):
 L,R=rr(m);Q=1<<20;C0=R
 lookup={e:k for k,e in enumerate(E)};H=np.zeros((len(R),len(E)),dtype=np.int32);SSf=np.array([[fl(x)for x in y]for y in SS]);ey={}
 if full:
  bare=json.load((D/'shared'/f'{m}.json').open())['0'];only={k for k,w in bare['y']};Rc=range(len(R))if '--all'in sys.argv else sorted(only)
 else:Rc=range(len(R))
 for fid in Rc:
  r,c=R[fid];C=[a for s,a in L if not s&~r];br=independent_bounds(C,r)
  if not full:
   for i,b in br.items():
    for j in range(30):
     if c>>j&1:H[fid,lookup[i,j]]=min([Q]+[floorcap(i,l,j,x,y)for l,x,y in b])
  else:
   ir=sorted(br);ar=np.asarray(C,dtype=float)[:,ir];MC=np.asarray(C,dtype=int);tests=0
   for j in range(30):
    if not(c>>j&1):continue
    rhs=SSf[ir,j]
    for il,i in enumerate(ir):
     out=linprog(-ar[:,il],A_ub=ar.T,b_ub=rhs,bounds=(0,None),method='highs-ds',options={'threads':1});assert out.success;co=np.rint(np.maximum(out.x,0)*10**8).astype(np.int64);u=co@MC
     # A rational height with a single exact golden scalar multiplier; direct floor makes a rigorous lower attainable share.
     val=min([Q]+[floorcap(i,l,j,int(u[i]),int(u[l]))for l in ir if u[l] and u[i]]) if u[i]else 0
     H[fid,lookup[i,j]]=val
  if full and fid%200==0:print('full primal explicit witnesses',fid,flush=True)
 np.save('/tmp/ico9sixpure/exp'+str(m)+str(int(full))+str(len(Rc)),H);K=csc_matrix(H[Rc],dtype=float)/Q
 z=linprog(np.ones(len(Rc)),A_ub=-K.T,b_ub=-np.ones(len(E)),bounds=(0,None),method='highs-ds',options={'threads':1});assert z.success;mm=np.ceil(np.maximum(z.x,0)*1e7).astype(np.int64);mc=int(min(H[Rc].T@mm));q=F(int(mm.sum())*Q,mc);o=dict(q=str(q),y=[(int(Rc[i]),int(mm[i]))for i in np.flatnonzero(mm)],min=mc,n=len(Rc))
 (D/'shared'/f'{m}_exact_primal{int(full)}_{len(Rc)}.json').write_text(json.dumps(o,separators=(',',':'))+'\n');print('RIGOROUS achieved 2^20-FLOOR independent rates PRIMAL: witness optimize genuine cell?',full,'faces',len(Rc),q,float(q),'strict?',q<11,flush=True)
if __name__=='__main__':main(int(sys.argv[1]),'--physical'in sys.argv)
