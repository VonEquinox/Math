"""Global ≥7 actual failed local balances for a hypothetical 11-vertex P section. Full exact tier-6 replay. The earlier ≤5 arithmetic and existing 21/2 ordinary-cover DRAT are also reproducible; optional --full recomputes both in this invocation."""
from pathlib import Path
import sys,tempfile,subprocess,shutil,gzip,os
from fractions import Fraction as F
from collections import Counter
from gamma_fast_verify import check,here
from stress_classes import classes
from verify_tight_gamma_six import go as tight
from verify_deformation_rectangles import verify
from verify_deformation_checkpoint import main as old
import json
def run():
 G=[(list(d),w)for d,w in classes(6)if len(d)==6];arch=[(list(map(int,s[1:])),int(s[0]))for l in (here/'gale_stress6_orbit_list.dat').read_text().splitlines() if(s:=l.split())];assert G==arch and len(G)==607 and sum(w for d,w in G)==61935
 if '--full'in sys.argv:old(5)
 else:assert 'PASS all sets of at most 5 missing' in (here/'gale_deformation_checkpoint5.log').read_text()
 X=Counter();raw=Counter();D0=[0,1,2,3,4,5]
 with tempfile.TemporaryDirectory(prefix='ico_gamma7_replay_')as td:
  t=Path(td);exe=t/'flats';subprocess.run(['g++','-std=c++17','-O3',str(here/'gamma_fast_verify.cpp'),'-o',str(exe)],check=True)
  first=True
  for i,(d,w)in enumerate(G):
   ok=check(d,exe,True,True)
   if ok:tag='strict fractional'
   elif d==D0:
    tag='integer DRAT';verify(30,d,True);log=(here/'gamma6_low_ordinary_drat.log').read_text();assert 's VERIFIED' in log
    if '--full'in sys.argv:
     key='_'.join(map(str,d));pfx=str(t/'ordinary');subprocess.run([sys.executable,str(here/'cone_cover_sat.py'),'30','1','source=partial_gamma_cones_'+key+'_1','out='+pfx],check=True)
     proof=t/'ordinary.drat';f=here/'gamma6_low_ordinary.drat.gz'
     with gzip.open(f,'rb')as a,proof.open('wb')as b:shutil.copyfileobj(a,b)
     dr=shutil.which('drat-trim')
     if not dr:
      dr=str(t/'drat-trim');subprocess.run(['cc','-O2',str(here.parent/'ico_mining/external/Cadical/test/cnf/drat-trim.c'),'-o',dr],check=True)
     res=subprocess.run([dr,pfx+'.cnf',str(proof)],check=True,capture_output=True,text=True);assert 's VERIFIED'in res.stdout;print('fresh independent DRAT PASSED',flush=True)
   else:tag='tight private';tight(d)
   X[tag]+=1;raw[tag]+=w
   if(i+1)%100==0:print('exact six-set orbit replay',i+1,'of 607',flush=True)
 assert X=={'strict fractional':604,'integer DRAT':1,'tight private':2};print('PASS global ≥7 actual failed local balance equations (hence ≥7 genuinely nonfull target vertices) in any hypothetical 11-vertex section outer for the icosidodecahedron P, any dimension. Six-element stress-active orbit proof classes',dict(X),'raw',dict(raw),'of 61935. This is not an unrestricted extension-complexity lower bound 12.',flush=True)
if __name__=='__main__':run()
