"""Complete three-real-line-slot exclusion. Verify every mandatory signed-core template, all physical five/six-failure branches, exact height trees, all current 17 genuinely undecided shape faces, then 1825 true split-pair cases (two actual twins per virtual) via physical coordinate caps, the common residual space, deletion-minor occupancy and four labels insufficient. Default separately checks the frozen primary support-only and secondary posterior results and regenerates the optimized alternative exact double description; --full also rebuilds shared prerequisites."""
from verify_polar_rankone_six import run,h
from polar_capacity_census import reps
from pathlib import Path
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json,os,sys
def scan(name,mode):
 keys=set();n=0;hist=Counter()
 for K,s in reps(4):
  tag='_'.join(map(str,K));entry=json.loads((h/f'polar_r2_3line_minor_{tag}.json').read_text());expected={(tuple(p),tuple(v),i)for p,v,ids in entry['keep']if len(p)==5 for i in ids}
  f=h/f'polar_r2_3line_{name}_{tag}.json';data=json.loads(f.read_text())if expected else []
  assert len(data)==len(expected)and{(tuple(x[0]),tuple(x[1]),x[2])for x in data}==expected
  for x in data:
   assert not x[5]and sum(x[4].values())==x[3]and set(x[4])<={mode};n+=x[3];keys.add((K,*map(tuple,x[:2]),x[2]));hist[x[3]]+=1
 assert(n,len(keys),hist[0])==(1825,17,8);return keys
def runall():
 if '--full'in sys.argv:
  run([sys.executable,'verify_polar_threeL_exactly_four.py','--full']);run([sys.executable,'verify_polar_threeL_marked_trees.py'])
 A=scan('treeq','five_incompatible');print('PASS matched all 17 actual baseline trees: eight have no simultaneously admissible twin pair, nine give exactly 1825 mandatory exterior sets, each killed by a support-only 5-clique after physical magnitude caps.',flush=True)
 B=scan('tree_radm','five_joint_posterior');assert A==B
 run(['g++','-O3','-std=c++17','golden_inequality_dd_rank.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_r23_joint_tree_indcheck']);os.environ['ICO_JOINT_DD']='/tmp/ico_r23_joint_tree_indcheck'
 with ThreadPoolExecutor(max_workers=4)as xp:list(xp.map(run,[[sys.executable,'polar_r2_3line_tree_fast.py',i,4]for i in range(4)]))
 assert A==scan('treefast','five_joint_posterior')
 print('PASS independent all 1825 witness groups, every one of all seventeen physical true-tree faces. A 6D eleven-source polar outer of total residual rank TWO has AT MOST TWO genuine source slots over the common line. At least THREE opposite pairs are necessary transversely; not a claim of unrestricted xc>=12.',flush=True)
if __name__=='__main__':runall()
