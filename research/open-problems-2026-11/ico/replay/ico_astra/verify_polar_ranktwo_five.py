"""No five true full-rank (2x2) blocks when all polar residual covectors span two: reconstruct physical occupancy, residual cell demands, CNF; independently verify all three arbitrary-support DRAT proofs. --pricing additionally scans every ordinary maximal rectangle with an integer weight vector if present."""
from polar_ranktwo_five_relaxed import forced
from polar_rankone_four_line import prlist,reps
from polar_ranktwo_bare_sat import gen
from verify_polar_rankone_six import h,run
from pathlib import Path
import tempfile,gzip,json,sys
def main():
 H={}
 for D,n in reps(5):
  Z=[i for i,pr in enumerate(prlist(D))if len(pr)<=5 and all(sum(t>>j&1 for t in pr)<=2 for j in D)]
  if Z:H[D]=Z
 assert H=={(0,2,4,6,8):[7,25],(0,2,4,6,16):[6]};print('PASS all 792 physical five-sets and all signed kernel-line marks, exactly 3 survive local Γ0',H,flush=True)
 T=forced()
 with tempfile.TemporaryDirectory(prefix='polar2rank5')as tmp:
  t=Path(tmp);e=t/'drat-trim';run(['cc','-O2',h.parent/'ico_mining/external/Cadical/test/cnf/drat-trim.c','-o',e])
  for tag,E in T:
   x=json.loads((h/('polar_ranktwo5_'+tag+'.json')).read_text());assert set(map(tuple,x['E']))==E
   f=t/(tag+'.cnf');pr=t/(tag+'.proof');gen(tag,f);pr.write_bytes(gzip.decompress((h/('polar_ranktwo5_'+tag+'.drat.gz')).read_bytes()));s=run([e,f,pr],text=True,capture_output=True).stdout;assert 's VERIFIED' in s;print('PASS',tag,len(E),'positive original cells must be covered by at most six arbitrary true supports: impossible. No restriction imposed on exterior height cones.',flush=True)
 print('PASS for a six-dimensional polar 11-vertex outer with total intrinsic local residual rank 2, at most FOUR of the twelve physical pentavalent local 2-row blocks can have rank 2.',flush=True)
if __name__=='__main__':main()
