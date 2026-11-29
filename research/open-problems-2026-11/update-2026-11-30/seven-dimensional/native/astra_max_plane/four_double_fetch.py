"""Construct small two-resource witnesses; only original exact incidence recount is positive, no solver NO is a proof. Rebuild s/c/period cells for subsequent complete residue analysis."""
from four_truecuts import *
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
from pathlib import Path
import json,os
xs0=np.array([[(h>>s)&1 for h in D]for s in pts]);cost=np.array([h in cut for h in D],dtype=int);z=np.ones(len(D));full=np.vstack([xs0,z,cost]);beta=(0,5,4,3,2,3)
def find(k,m,c,sec=2):
 slack=6*m+2*c-15*k;ix=[j for j,h in enumerate(D)if h in cut or 6-h.bit_count()<=slack];a=full[:,ix];res=milp(np.zeros(len(ix)),integrality=np.ones(len(ix)),bounds=Bounds(0,np.full(len(ix),m)),constraints=LinearConstraint(csc_matrix(a),[k]*15+[m,c],[np.inf]*15+[m,c]),options={'time_limit':sec,'mip_rel_gap':0,'threads':1});r=res.x
 if r is None:return None
 v=np.rint(r).astype(int);assert min(v)>=0 and min(a[:15]@v)>=k and a[15]@v==m and a[16]@v==c;return {str(D[j]):int(x)for x,j in zip(v,ix)if x}
def main(out,ks,sec):
 out=Path(out);out.mkdir(exist_ok=True,parents=True)
 for k in ks:
  d=beta[k%6];m0=(25*k+11)//12;hi=(15*k+d)//6
  for m in range(m0,hi+2):
   c=max(0,(15*k+d-6*m+1)//2);f=out/f'k{k}-m{m}-c{c}.json'
   if f.exists():continue
   w=find(k,m,c,sec)
   if w:f.write_text(json.dumps(w,separators=(',',':')))
   print(k,m,c,'yes' if w else 'open',flush=True)
if __name__=='__main__':main(sys.argv[1],map(int,sys.argv[3:]),float(sys.argv[2]))
