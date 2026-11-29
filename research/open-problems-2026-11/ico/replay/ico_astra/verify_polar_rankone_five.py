"""One-command five-failure exclusion on the six-dimensional polar intrinsic-rank-one branch. Full option also repeats the separate preceding D<=5 bound and independently rediscovers the last primal certificate."""
from verify_polar_rankone_six import run,h
from pathlib import Path
from itertools import combinations
import sys,json,tempfile
def main():
 if '--full'in sys.argv:run([sys.executable,'verify_polar_rankone_six.py'])
 run(['g++','-std=c++17','-O3','polar_gamma_dd.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_polar_dd']);run([sys.executable,'polar_rankone_plane.py',5])
 ds=[(0,2,4,6,8),(0,2,4,6,16),(0,2,4,8,10),(0,2,4,12,14),(0,2,4,12,23)]
 with tempfile.TemporaryDirectory(prefix='ico_polar_five_')as tt:
  t=Path(tt);g=t/'g';q=t/'q';run(['g++','-std=c++17','-O3','polar_rankone_plane.cpp','-o',g]);out=run([g],input=(h/'polar_rankone_5.dat').read_text(),text=True,capture_output=True).stdout;assert out==(h/'polar_rankone_5.log').read_text();assert 'passed also private 266 raw target sets remaining 300' in out.splitlines()[-1];print(out.splitlines()[-1],flush=True)
  run(['g++','-O3','-std=c++17','polar_rankone_integer.cpp','-o',q])
  for ix,d in enumerate(ds):
   a=t/('_'.join(map(str,d))+'.dat');run([sys.executable,'polar_rankone_integer.py',a,*d]);ls=a.read_text().splitlines();n,g0,p=map(int,ls[0].split());end=ls[-p:];selected=[i for i in range(p)if ix or i not in {20,23,24,25,34}];ls[0]=f'{n} {g0} {len(selected)}';o=run([q,0],input='\n'.join(ls[:-p]+[end[i]for i in selected])+'\n',text=True,capture_output=True).stdout;rr=o.splitlines();assert len(rr)==len(selected)and all(x.endswith(' NONE')for x in rr);print('PASS exact typed global cover',d,'original physical profiles',p,'accounted here',len(selected),'search nodes',sum(int(x.split()[x.split().index('branches')+1])for x in rr),flush=True)
  run(['g++','-O3','-std=c++17','polar_fixed_generic.cpp','-o','/tmp/ico_polar_fixedN'])
  out=run([sys.executable,'polar_rankone_five_bands.py',20,24,25,34],capture_output=True,text=True).stdout;print(out,end='',flush=True);assert out.count('strict? True')==4
  if '--full'in sys.argv:run([sys.executable,'polar_five_last_apex.py'])
  run([sys.executable,'polar_five_apex_sparse_independent.py'])
 print('PASS all 792 physical five-target sets and all finite occupancy profiles. In any eleven-vertex six-dimensional outer for Z with intrinsic polar residual rank ONE, there are exactly FOUR genuinely failed pentavalent vertices. No statement of existence or unrestricted rank bound.',flush=True)
if __name__=='__main__':main()
