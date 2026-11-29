"""Every normalized 7D system on either certified five-cut tree must hit its sole triple-matching diagonal in every noncut. Remove failing labelled choices before the rich-coordinate integer propagation, never use a time-out as NO."""
from seven19_bulk_orbit_prices import get
from seven19_orbit_integer import solve
from seven19_orbit_proof import test
from pathlib import Path
from itertools import combinations
import numpy as np,json,sys,os,time
def diagonal(g):
 assert g in (184844288,218693632);allE=list(combinations(range(8),2));edges=[e for j,e in enumerate(allE)if g>>j&1];mm=[M for M in combinations(edges,3)if len(set(sum(M,())))==6];assert len(mm)==1;return np.array([s-1 for s in range(1,128)if all(((s>>i^s>>j)&1)==0 for i,j in mm[0])])
def cut(J):
 assert J['layers']==[min(i.bit_count(),8-i.bit_count())-1 for i in range(1,128)];side=diagonal(J['graph']);assert len(side)==15;op={};orig=leg=0
 for k,W in J['options'].items():orig+=len(W);op[k]=W[np.any(W[:,side],axis=1)];leg+=len(op[k])
 print('diagonal postfilter',orig,'native choices to',leg,flush=True);return{**J,'options':op}
if __name__=='__main__':
 ds=Path(sys.argv[1]);dr=Path(sys.argv[2]);dr.mkdir(exist_ok=True,parents=True);J=cut(get(ds/'deep.json'));ids=json.loads((ds/'ids').read_text());sec=float(sys.argv[3])if len(sys.argv)>3 else 0
 for k,i in enumerate(ids):
  if any((z:=p/f'{i}.json').exists()and json.loads(z.read_text())['st']=='NO'for p in (ds/'multi',ds/'multi4')):continue
  fd=dr/f'{i}.json'
  if fd.exists():continue
  z=solve(J,k,time.monotonic()+sec)
  if z['st']=='NO':n=test(J,k,z['tree']);fd.write_text(json.dumps(z,separators=(',',':')));print('true new normalized diagonal qualification',i,n,flush=True)
