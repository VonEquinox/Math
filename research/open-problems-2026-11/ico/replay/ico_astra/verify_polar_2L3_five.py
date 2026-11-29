"""Independent true marked three-pair catalogue for five/six physical failed blocks (<=2 true L vertices). --ds covers the two-group common-real-sheet case; default also checks the three disjoint pairs. --fresh rebuilds all the colored signed arrangement menus before any exact height step. Only declare full scope if every actual physical remaining case has been checked."""
from verify_polar_rankone_six import h,run
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import os,sys,json
def main():
 os.chdir(h);modes=['DS']if '--ds'in sys.argv else ['DS','SSS'];
 if '--fresh'in sys.argv:
  for mode in modes:run([sys.executable,'polar_r2_twoline_three_pairs.py',mode])
 run([sys.executable,'polar_r2_three_line_concurrence.py']);
 for mode in modes:
  vals=json.loads((h/f'polar_r2_2l3_{mode}_5.json').read_text());assert sum(len(s[-1])for s in vals)=={'SSS':5,'DS':13}[mode];assert sum(x[1]*x[2]for x in vals)=={'SSS':71280,'DS':332640}[mode];assert sum(x[1]*x[3].get('ok',0)for x in vals)=={'SSS':300,'DS':1260}[mode]
  ss=json.loads((h/f'polar_r2_2l3_{mode}_6.json').read_text());assert sum(len(z[-1])for z in ss)==0 and sum(x[1]*x[2]for x in ss)=={'SSS':55440,'DS':166320}[mode]
  print('PASS complete actual 5/6-target signed catalog',mode,flush=True)
 run(['g++','-O3','-std=c++17','golden_inequality_dd_rank.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_2l3_ind_rays']);os.environ['ICO_JOINT_DD']='/tmp/ico_2l3_ind_rays';os.environ['ICO_EXCEPTIONAL_GAMMA']='/tmp/ico_polar_rankdd'
 for mode in modes:
  v=json.loads((h/f'polar_r2_2l3_{mode}_5.json').read_text());
  def check(i):
   if mode=='DS':run([sys.executable,'polar_2L3_exact_five.py',mode,i]);Z=json.loads((h/f'polar_exact_2L3_DS_{i}.json').read_text());
   else:run([sys.executable,'polar_2L3_five_hierarchy.py',i]);Z=json.loads((h/f'polar_hier_2L3_SSS_{i}.json').read_text());
   assert len(Z)==len(v[i][-1]);assert not any(o[-1]for o in Z);assert [(q[1],q[2])for q in Z]==[(p,n)for p,n in v[i][-1]];return Z
  with ThreadPoolExecutor(max_workers=2)as ex:res=sum(list(ex.map(check,(0,1))),[])
  if mode=='DS':assert sum(x[3].get('joint_radon',0)for x in res)==49
  print('PASS all true five-failure core cases',mode,len(res),'no remaining.',flush=True)
 print('PASS scope:',modes,'three actually marked transverse opposite pairs in this precise family cannot cover five or six truly failed polar target blocks in a six-dimensional eleven-source outer of total residual rank two.',flush=True)
if __name__=='__main__':main()
