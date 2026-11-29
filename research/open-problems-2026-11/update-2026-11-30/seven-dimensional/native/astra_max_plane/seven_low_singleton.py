"""For true (7,7,19) covers, if any row has harmonic weight<1596/5040, every other row has unit weight. Exact filtering of this potentially large tail using prices generated exclusively from 1688 noncut unit rows. The cutoff 1596: total deficit4284, and every nonunit maximal has deficit at least840 (wedge included)."""
from seven_fixed_unit_fiber import make,cut,edges
from pathlib import Path
import sys,numpy as np
from scipy.optimize import linprog
def main(f,path):
 L,A=make(5040);z=np.loadtxt(f,dtype=int,ndmin=2);dest=Path(path);dest.mkdir(exist_ok=True,parents=True)
 for g,p,tri in z:
  if p not in range(1,11):continue
  ed=[i for i in range(28)if int(g)>>i&1];t=19-p;d=np.maximum(0,7-cut[:,ed].sum(axis=1));rng=np.random.default_rng(g);prices=[]
  for i in range(14):
   dv=np.maximum(.01,d+(rng.normal(size=127)*[.0,.1,.3,.8][i%4])); v=linprog(-dv,A_ub=A.T,b_ub=np.ones(len(L)),bounds=(0,1),options=dict(threads=1));y=np.rint(v.x*10**6).astype('int64');M=int(np.max(y@A.astype(int)));T=int(y@d)-(t-1)*M;prices.append((T,*y.tolist()))
  np.savetxt(dest/f'g{g}.p',np.array(prices),fmt='%d')
if __name__=='__main__':main(*sys.argv[1:])
