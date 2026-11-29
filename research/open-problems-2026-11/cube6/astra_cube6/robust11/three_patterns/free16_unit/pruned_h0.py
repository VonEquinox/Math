"""Independent restricted high rows only valid at h=0 with at most one singleton mark, proved by two-anchor gamma. Outer statuses in separate files, no edits to the generic original ledger."""
from tempfile import TemporaryDirectory
from pathlib import Path
from shutil import copytree,copy2
import subprocess,json,sys,os
p=Path(__file__).resolve().parent;s=p.parents[2]/'pair_small_exact';X=p/'k16m39';J=json.loads((X/'jobs.json').read_text());env={**os.environ,'TARGET_K':'16','TARGET_M':'39'}
def run(*x,**kw):return subprocess.run([str(j)for j in x],check=True,**kw)
with TemporaryDirectory()as temp:
 t=Path(temp);copytree(s/'include',t/'include');(t/'src').mkdir();f=(s/'src/high.cpp').read_text();old='for(int j=0;j<462;j++){auto t=cols[j];sort(t.begin(),t.end());if(t[6]==5)pool[0].push_back(j);';new='for(int j=0;j<462;j++){if(inh[j] || fee[j]) continue;auto t=cols[j];sort(t.begin(),t.end());if(t[6]==5)pool[0].push_back(j);';assert f.count(old)==1;(t/'src/high.cpp').write_text(f.replace(old,new));run('g++','-O3','-std=c++17',t/'src/high.cpp','-o',t/'high')
 for i in [13,21,29,14,22,30]:
  cf,a,b,c,e,P,T,h,G=J[i];assert not h and cf in('cfg-h0-none.dat','cfg-h0-0.dat','cfg-h0-2.dat');assert not a and not b;up=t/'up';low=t/'lo';hfile=t/'hi';lfile=t/'low';up.write_text(f'{X/cf} {a} {b} {c} {e} {P} {hfile}\n');low.write_text(f'{X/cf} {hfile} {lfile}\n')
  run(t/'high',up,env=env,stdout=subprocess.DEVNULL);hs=list(map(int,hfile.open().readline().split()));log=X/f'{i}.log'
  if log.exists():
   orig=list(map(int,log.read_text().splitlines()[0].split()))[1:];assert orig==hs
   if i in (13,21,29):print('PASS controls same unfiltered high mass',i,hs,flush=True);continue
  x=subprocess.run([s/'bin/low',low],env=env,stdout=subprocess.DEVNULL);assert x.returncode in(0,7);ll=lfile.read_text().splitlines()
  if x.returncode==7:print('NATIVE yes',i,next(x for x in ll if x.startswith('TRUE')),flush=True);break
  assert len(ll)==hs[-1]+1 and ll[-1].startswith(f'COMPLETE 0 range 0 {hs[-1]} labels {hs[-2]}')and ll[-1].endswith('native systems zero');(X/f'{i}.pruned').write_text(json.dumps([i,hs,ll[-1]]));print('PASS restricted h0',i,hs,ll[-1],flush=True)
