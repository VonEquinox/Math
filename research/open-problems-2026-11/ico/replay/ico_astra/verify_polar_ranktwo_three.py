from verify_polar_rankone_six import h,run
from polar_rankone_four_line import reps,prlist
import tempfile,subprocess,sys,os,json
from pathlib import Path
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
def main():
 if '--prerequisites'in sys.argv:run([sys.executable,'verify_polar_balanced_fourdim.py'])
 run([sys.executable,'polar_rankone_plane.py',3])
 with tempfile.TemporaryDirectory(prefix='r2three')as t:
  g=Path(t)/'g';run(['g++','-O3','-std=c++17','polar_rankone_plane.cpp','-o',g]);o=run([g],input=(h/'polar_rankone_3.dat').read_text(),text=True,capture_output=True).stdout;assert o==(h/'polar_rankone_3.log').read_text();print(o.splitlines()[-1],flush=True)
 # The rank-by-active-hyperplanes implementation uses a different DD tie ordering. Require every one of the stored allowed marked-support trace unions again.
 run(['g++','-O3','-std=c++17','golden_inequality_dd_rank.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_r2tree3_alt'])
 for D,sz in reps(3):
  tag='_'.join(map(str,D));f=h/('polar_ranktwo3_s4_'+tag+'.json');X=json.loads(f.read_text());P=prlist(D);assert {a for a,s,r in X['individual']}=={i for i,p in enumerate(P)if len(p)==4 and max(sum(t>>j&1 for t in p)for j in D)<=2}
 def shape(i):
  en=dict(os.environ,ICO_R2_SLOTS='4',ICO_JOINT_DD='/tmp/ico_r2tree3_alt',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1');ordered=list(reps(3));paths=[h/('polar_ranktwo3_s4_'+'_'.join(map(str,d))+'.json')for j,(d,n)in enumerate(ordered)if j%3==i];before=[p.read_bytes()for p in paths];o=subprocess.run([sys.executable,'polar_ranktwo_three_forest.py',str(i),'3'],cwd=h,env=en,text=True,capture_output=True,check=True).stdout;assert before==[p.read_bytes()for p in paths];return [l for l in o.splitlines()if l.startswith('FINAL')]
 with ThreadPoolExecutor(max_workers=3)as pool:
  for lines in pool.map(shape,range(3)):
   for s in lines:print(s,flush=True)
 def cases(i):return run([sys.executable,'polar_ranktwo_three_cover.py',i,4,4,15,'--replay'],capture_output=True,text=True).stdout
 with ThreadPoolExecutor(max_workers=4)as pool:
  o=list(pool.map(cases,range(4)))
 n=0
 for r in o:
  l=r.splitlines()[-1];print(l,flush=True);_,_,i,a,b=l.split();assert a==b;n+=int(a)
 assert n==371;print('PASS all 220 physical three-sets and all 17 signed-line marks, 371 complete independent certificates after refetching exact height cones. Total polar residual rank two entails at most TWO pentavalent local blocks of rank two.',flush=True)
if __name__=='__main__':main()
