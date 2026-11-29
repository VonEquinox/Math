"""Regenerate every true colored five-slot/four-failure joint line tree from its four physical target rays, ignoring old plane-menu provenance. Compare genuine simultaneous physical row/column envelopes rather than extreme-ray indexing; an independent exact rank-of-zero-face adjacency test can generate those rays in a different order. Then verify the simultaneous 1080-rank-ten-minor sieve and its stated remainder."""
from polar_r2_three_line_four import *
from polar_rankone_four_line_cones import calc,pre
from verify_polar_rankone_six import run
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from collections import Counter
import os,sys

def go():
 if '--full'in sys.argv:run([sys.executable,'verify_polar_threeL_exactly_four.py','--full'])
 run([sys.executable,'polar_r2_three_line_cores.py',4])
 run(['g++','-O3','-std=c++17','golden_inequality_dd_rank.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_r23_joint_tree_chk'])
 os.environ['ICO_JOINT_DD']='/tmp/ico_r23_joint_tree_chk';_,_,M,V=pre([]);ids=ref(list(zip(*V)))[0];B=[V[i]for i in ids];assert len(B)==9
 count=Counter()
 for K0,n,c,sc in json.loads((h/'polar_r2_3line_cores4.json').read_text()):
  K=tuple(K0);tag='_'.join(map(str,K));f=old(K);od={f[z['p']]:z for z in json.loads((h/f'polar_four_tree_{tag}.json').read_text())['profiles']};od.update({tuple(p):v for p,v in json.loads((h/f'polar_r2_3line_extra_{tag}.json').read_text())});U={p for v,_ in sc for p,V in [form(K,v)]if len(p)==5}
  for pr in U:
   z=calc(K,0,pr,B);raw=od[pr];assert z is not None and z['possible']==raw['possible']and z['rays']==raw['rays']and z['dim']==raw['dim'];nor=lambda q:{tuple(map(tuple,t))for k,t in q.get('face_tuples',[])};assert nor(z)==nor(raw);count['uncolored']+=1
  count['colored']+=len(sc);print('PASS all genuine tree row/column envelope reconstructions',K,len(U),'independent adjacency and ray ordering',flush=True)
 def verify(sh):
  run([sys.executable,'polar_r2_three_line_four_minor_sieve.py',sh,3])
 with ThreadPoolExecutor(max_workers=3)as pool:list(pool.map(verify,range(3)))
 st=Counter();nf=0;nr=0;tags=[];kind=Counter()
 for K,i in reps(4):
  F=json.loads((h/('polar_r2_3line_minor_'+'_'.join(map(str,K))+'.json')).read_text());st.update(F['st']);q=[(p,v,j)for p,v,j in F['keep']if len(p)==5];nr+=len(q);nf+=sum(len(j)for p,v,j in q)
  if q:tags.append(K)
  for p,v,F in q:
   js=[(sum(t>>j&1 for t in p),sum(t>>j&1 for t in v))for j in K];kind[sum(a==1 for a,b in js),sum(b==0 for a,b in js),tuple(sorted(t.bit_count()for t in v))]+=len(F)
 assert count['colored']==148 and st=={'real_2_miss':7009,'balanced':83,'twin_internal':18,'cross_twins':1,'survive':19}and(nr,nf,len(tags))==(14,17,8)and kind=={(1,1,(1,2)):8,(0,1,(1,2)):8,(0,0,(2,2)):1}
 print('PASS original signed catalogue and every five-core true tree, 7130 joint families reduced to 19 by genuine all-paired minors, two squares independently dead => 14 colored trees, 17 joint faces in 8 physical H3 orbits. Refutes NO model surviving these tests by itself.',flush=True)
if __name__=='__main__':go()
