"""Independent reconstruction of the actual set of charts requiring exclusion on each side, then exact no-timeout completion of the 398 target side/chart outcomes. Distinct m with the same circuit dictionary all contribute via provenance, not just its first recorded cyclic representation. The 4D baseline also has an unrelated full-stabilizer search."""
from pathlib import Path
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import json,tempfile,subprocess,os,sys
h=Path(__file__).resolve().parent
def go():
 P=json.loads((h/'folded_nine_types_provenance.json').read_text());L={int(q.split()[0]):q for q in(h/'folded_nine_signed_charts.dat').read_text().splitlines()};A={}
 for s,lev in[(0,5),(1,4)]:
  need={int(i)for i,r in P.items()if any(m<=lev for m,v in r)};assert len(need)==[297,101][s];A[s]={}
  for a in('native','medium','strong','line','small'):
   for f in list(h.glob(f'folded_nine_{a}_{s}_*.dat'))+[h/f'folded_nine_{a}_{s}.dat']:
    if not f.exists():continue
    for line in f.read_text().splitlines(keepends=True):
     if not line.endswith('\n'):continue
     v=list(map(int,line.split()));i,z,_,nodes=v[:4];
     if i not in need or z!=0:continue
     e=1 if a in('strong','small')else 0
     if i not in A[s]or nodes<A[s][i][0]:A[s][i]=(nodes,e)
  assert set(A[s])==need;print('PASS every necessary small actual-direction representative present',s,len(need),flush=True)
 with tempfile.TemporaryDirectory(prefix='f9floor')as tmp:
  t=Path(tmp);bins=[t/'basic',t/'strong']
  for b,sc in zip(bins,['folded_nine_face_mapping.cpp','folded_nine_propagation.cpp']):subprocess.run(['g++','-O3','-std=c++17',h/sc,'-o',b],check=True)
  tasks=[]
  for s in A:
   for e in range(2):
    for sh in range(3):
     ids=sorted(i for i,(_,v)in A[s].items()if v==e and i%3==sh)
     if ids:tasks.append((s,e,sh,ids))
  def task(q):
   s,e,sh,ids=q;f=t/f'f{s}_{e}_{sh}';o=f.with_suffix('.out');f.write_text('\n'.join(L[i]for i in ids)+'\n');r=subprocess.run([bins[e],h/'folded_nine_native.dat',f,o,str(s),'0','1','2000000'],capture_output=True,text=True,check=True);vv={int(a[0]):int(a[1])for l in o.read_text().splitlines()if(a:=l.split())};assert set(vv)==set(ids)and not any(vv.values());print(r.stdout.strip(),flush=True)
  with ThreadPoolExecutor(max_workers=4)as pp:list(pp.map(task,tasks))
 print('PASS distinct-physical-directions theorem for the actual 20x17 cost2 residual: any true 5D small shore requires at least 6 unoriented transverse lines on its 17-column side, or at least 5 on its dual side. Four-dimensional and lower have been excluded separately; no assertion that width9 or unrestricted width11 is impossible.',flush=True)
if __name__=='__main__':go()
