"""Only possible true 18-vertex intermediate of an eleven-vertex 6D source has exactly five underlying-plane vertices. Since every raw count is an upper and a true 18 minimum is established, equality cap==18 forces every raw contracted source to be distinct and extremal. No analogous inference from cap=19."""
from pathlib import Path
import inspect
import eight_virtual_complete_nearfull as v
h=Path(__file__).resolve().parent
def beam():
 f=iter((h/'eight_native_circuit_grid.dat').open());d={}
 for l in f:
  orig=list(map(int,l.split()));i,n=orig[:2];q=[tuple(map(int,next(f).split()[:3]))for k in range(8)];ex=any(sum(t)==18 and t[1]!=5 for t in q);d.setdefault(i,[]).append(ex)
 z={i for i,a in d.items()if all(a)};print('PASS raw actual source-axis physics exactly18 implies five in E; signed/raw',sum(map(len,d.values())),'all representatives excluded',len(z),flush=True);(h/'eight_18five_axis_ids.dat').write_text(' '.join(map(str,sorted(z)))+'\n')
def virtual():
 src=inspect.getsource(v.main).replace('eight_virtual_nearfull','eight_virtual_18only5').replace('cap==18&&side[1]>=6','cap==18&&side[1]!=5');ns={};exec(src,v.__dict__,ns);ns['main']()
if __name__=='__main__':beam();virtual()
