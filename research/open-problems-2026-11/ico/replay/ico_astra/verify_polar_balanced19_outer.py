"""Budget19 rigorous signed-slope reductions and 15 necessary true two-level physical endpoint masses over sqrt(5). DRAT verified independently of SAT discovery. The combined theorem applies to the genuine balanced 4-section of a 6-dimensional, 11-source polar outer with total residual rank exactly 2, not the unrestricted 11/12 issue."""
from verify_polar_rankone_six import h,run
from polar_cutgraph_budget import budget
from verify_polar_b17_cut_rigidity import end
from polar_b17_last_joint import run as joint
from concurrent.futures import ThreadPoolExecutor
import os,sys
def task(z):
 k,r=z
 if z==(3,16385):return run([sys.executable,'polar_b18_cut_joint.py',k,r,'--replay'])
 tag=f'polar_b19_joint_{k}_{r}'
 if (h/f'{tag}.json').exists():return joint(0,0,True,k,r,tag)
 if (h/'polar_cut_endpoint_drat'/f'{k}_{r}.gz').exists():return end(k,r)
 from polar_b19_intrinsic_mother import audit
 return audit(k,r)
def main():
 os.chdir(h);
 if '--endpoints'not in sys.argv:run([sys.executable,'verify_polar_balanced19_slopes.py'])
 A=[]
 for k in(2,3):
  z,R=budget(k,19,True);assert len(R)=={2:10,3:5}[k]
  for r,n,c in R:A.append((k,r))
 assert len(set(A))==15
 with ThreadPoolExecutor(max_workers=3)as pool:list(pool.map(task,A))
 print('PASS every one of the 15 true two-level physical fixed-cut endpoint representatives at balanced-section budget19 independently verified. Combined with slope rigidity, a six-dimensional polar eleven-vertex outer of total residual rank exactly 2 must have at least TWENTY vertices in the balanced four-section. Not a proof that an unrestricted factorization of width eleven is impossible.',flush=True)
if __name__=='__main__':main()
