"""Budget-eighteen: independently rebuild all modular signed-face CNFs except the intentionally *admitted* 3 cuts and five physical two-axis orbits, verify real projective lifting and the continuous 3-level pencil classification; then every admissible fixed-cut endpoint mandatory physical matrix must have nonnegative rank>=12. No assumption of global symmetry or a two-level coefficient a priori. Optional --slope checks first part while waiting for all endpoint certificates."""
from verify_polar_rankone_six import h,run
from polar_b17_slope_sat import cnf
from polar_cutgraph_budget import budget,target
from verify_polar_b17_cut_rigidity import end
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import tempfile,gzip,json,hashlib,sys,os
def main():
 os.chdir(h);G={};X=json.loads((h/'polar_balanced_equivariant_p11r4.json').read_text());candidate={0,1,2,3,5,7,10,12};n=0
 if '--fresh'in sys.argv:run([sys.executable,'polar_balanced_equivariant_lines.py',11,4])
 for i,o,c in X['orbits']:G.setdefault(tuple(c),[]).append((i,o))
 def ctask(w):
  C,R=w
  if any(i in candidate for i,n in R):assert all(i in candidate for i,n in R);return 0,0
  ix=R[0][0];S=h/'polar_b18_slope_status';t=json.loads((S/f'{ix}.json').read_text());assert t['status']=='NONE'and t['ids']==[i for i,n in R]
  F,v=cnf(C,18);st=f'p cnf {v} {len(F)}\n'+''.join(' '.join(map(str,l))+' 0\n'for l in F);assert hashlib.sha256(st.encode()).hexdigest()==t['hash'];p=(S/f'{ix}.gz').read_bytes();
  with tempfile.TemporaryDirectory(prefix='b18ind')as td:
   d=Path(td);f=d/'c';q=d/'p';f.write_text(st);q.write_bytes(gzip.decompress(p));o=run(['/tmp/ico_drattrim',f,q],capture_output=True,text=True).stdout;assert 's VERIFIED'in o
  return 1,sum(k for i,k in R)
 with ThreadPoolExecutor(max_workers=4)as pool:R=list(pool.map(ctask,G.items()))
 stat=[sum(x)for x in zip(*R)];print('PASS every modular proof outside deliberately admitted 166-point real-lift superset: exact literal proof formulas and physical directions',stat,flush=True);assert stat[1]==15939
 run([sys.executable,'polar_b17_rigidity.py',18]);run([sys.executable,'verify_polar_threelevel_pencils.py']);print('PASS all real budget18 slopes are two-level cuts. No modular timeout was treated as exclusion.',flush=True)
 if '--slope'in sys.argv:return
 A=[]
 for k in (2,3):z,rep=budget(k,18,True);A.extend((k,r,n)for r,n,c in rep)
 assert A==[(2,16,4),(2,160,2),(2,544,2),(2,640,2),(2,16416,8),(2,49152,1),(3,16385,6)]
 def audit(t):
  k,r,n=t
  if r in (160,49152):return end(k,r)
  return run([sys.executable,'polar_b18_cut_joint.py',k,r,'--replay'])
 with ThreadPoolExecutor(max_workers=4)as pool:list(pool.map(audit,A))
 print('PASS all seven actual H3 fixed-cut omitted-endpoint orbits at budget18 via only 30 universally valid physical rows. Thus every 6D polar eleven-source outer of intrinsic total residual rank2 has at least NINETEEN vertices in its balanced four-section; not an unrestricted lower of 12.',flush=True)
if __name__=='__main__':main()
