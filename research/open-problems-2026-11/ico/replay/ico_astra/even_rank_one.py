"""Any rank-one midpoint matrix forces every label to contain both axis-pair projections on that shore. Exact support-family relaxation, no equivariance."""
from aggregate_orbits import *
from equivariant_cnf import groupelt
from fractions import Fraction
inv,p=groupelt('central');road=[(i,inv[i])for i in range(32)if i<inv[i]];vc=[(j,inv[32+j])for j in range(30)if j<inv[32+j]]
def full(a,pair):return all((a>>i&1)or(a>>j&1)for i,j in pair)
def scan():
 t=np.load(RFILE);rr=t['reps'];data=t['counts'].astype('int64');sz=t['sizes'].astype('int64')
 for side in range(2):
  sel=[i for i,(r,c,w)in enumerate(rr)if full(int([r,c][side]),[road,vc][side])];num=sum(int(rr[i][2])for i in sel);v,b,h=dual(data[sel],sz);print('side',side,'orbits',len(sel),'candidates',num,'frac lower',v/b,'w',h,'exact',v,b,flush=True)
if __name__=='__main__':scan()
