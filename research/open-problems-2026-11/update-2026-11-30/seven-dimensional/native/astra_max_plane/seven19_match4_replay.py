"""Complete cold certificate replay for the 4-disjoint-actual-cuts graph in 7D, 19 sheets 7-fold. No floating LP and no presaved negative search log read. Run in a fresh temp folder."""
from pathlib import Path
from itertools import permutations
from collections import Counter
import os,subprocess,sys,numpy as np,json
P=Path(__file__).resolve().parent;S=P.parent/'astra_cube6/small'
def main(w):
 w=Path(w).resolve();w.mkdir(exist_ok=True,parents=True)
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 for k in ('SEVEN_CHAIN_STOP','SEVEN_MATCH_ORDER'):env.pop(k,None)
 def run(q,fd=None):return subprocess.run(list(map(str,q)),cwd=w,env=env,check=True,stdout=fd)
 def exe(q,src):
  ex=w/q
  if not ex.exists()or src.stat().st_mtime>ex.stat().st_mtime:
   sp=w/(q+'-build.cpp');inc='\n'.join('#include <'+h+'>'for h in 'algorithm array vector map set unordered_map unordered_set iostream fstream numeric cstdint cstdlib cstring cmath stdexcept tuple utility string cassert sstream functional limits queue bitset climits iterator chrono'.split());sp.write_text(src.read_text().replace('#include <bits/stdc++.h>',inc).replace('#include<bits/stdc++.h>',inc));run(['c++','--param','ggc-min-expand=12','--param','ggc-min-heapsize=8000','-O2','-std=c++17',sp,'-o',ex])
  return ex
 cat=P/'seven_augmented_orbits.tsv';run([exe('cramer',P/'seven19_cramer_catalog.cpp'),cat]);charge=w/'charge';env['SEVEN_CHARGE_PATH']=str(charge)
 with charge.open('w')as f:run([exe('make-charge',P/'seven_projected_charge.cpp'),cat,S/'classes.txt'],f)
 tbl=w/'walsh-tables';prof=w/'profiles';jpath=w/'graph-options.json';inp=w/'aggregate.in';ocs=w/'occupations'
 run([sys.executable,P/'seven19_walsh_tables.py',tbl])
 with prof.open('w')as f:run([exe('walsh',P/'seven19_walsh_fast.cpp'),4,tbl],f)
 assert len(prof.read_text().splitlines())==850
 run([sys.executable,P/'seven19_match4_orbits.py',tbl,prof,jpath]);J=json.loads(jpath.read_text());assert len(J['options'])==179 and sum(map(len,J['options'].values()))==2297
 with inp.open('w')as f:
  print(*J['target'],len(J['options']),file=f)
  for i,l in J['options'].items():
   print(i,len(l),file=f)
   for op in l:print(*op,file=f)
  print(len(J['profiles']),file=f)
  for k,(ex,L)in enumerate(J['profiles']):print(k,len(L),*(q for j in L for q in j),file=f)
 with ocs.open('w')as f:run([exe('occup',P/'seven19_match_occup.cpp'),inp],f)
 sols=ocs.read_text().splitlines();assert len(sols)==391 and len({int(s.split()[0])for s in sols})==80
 raw=w/'indexed.cpp';pp=w/'paired.cpp';run([sys.executable,P/'seven19_chain_fast.py',raw]);run([sys.executable,P/'seven19_paired_chain.py',raw,pp]);ex=os.environ.get('SEVEN_MATCH_OVERRIDE')or exe('true-chain',pp);env['SEVEN_MATCH_EXE']=str(ex)
 # Probe two independent occupancy labels, capacities 1, different real geometries.
 eqs=sorted(set(permutations((-1,0,0,0,0,1,1,1))))[::12][:25];X=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)]);A=X@np.array(eqs).T==1
 chosen=[0,2,4,7,9];D=A[:,chosen].sum(axis=1);g=138420225;test=w/'positive-control'
 with test.open('w')as f:
  print(g,5,len(eqs),0,2,file=f);print(*range(8),file=f);print(*D,file=f);print('',file=f);print(3,2,file=f)
  for i,v in enumerate(eqs):
   m=sum(1<<k for k,b in enumerate(A[:,i])if b);print(i,1,i%2,1,*v,m%(1<<64),m>>64,file=f)
 z=subprocess.run([ex,test,'900000','9000000'],capture_output=True,text=True,env=env,check=True);sel=list(map(int,next(s for s in z.stdout.splitlines()if s.startswith('YES ')).split()[1:]));assert len(set(sel))==len(sel)==5 and sum(i%2 for i in sel)==2 and min(A[:,sel].sum(axis=1)-D)>=0
 dst=w/'original-target';run([sys.executable,P/'seven19_match4_native.py',tbl,jpath,ocs,dst,'700000000'])
 fs=list(dst.glob('*.log'));assert len(fs)==391
 for f in fs:
  parts=f.read_text().split();assert 'NO'in parts and not {'YES','OPEN'}.intersection(parts),f
 print('PASS: four disjoint true cuts excluded; 850 complete layer profiles, 391 original-label trees, positive with two exact quotas',flush=True)
if __name__=='__main__':main(sys.argv[1])
