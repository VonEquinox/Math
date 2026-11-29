"""Finite signed-chart census, NOT an exclusion of eight directions. --full recomputes chart/slot/dictionary enumerations; the default rebuilds all explicit analytic consequences on their stored data."""
from pathlib import Path
from collections import Counter
import subprocess,sys,tempfile,os
h=Path(__file__).resolve().parent
def run(a,**k):return subprocess.run(list(map(str,a)),cwd=h,check=True,**k)
def main():
 with tempfile.TemporaryDirectory(prefix='ico8front')as tx:
  t=Path(tx)
  def ex(a):
   p=t/a;run(['g++','-O3','-std=c++17',a+'.cpp','-o',p]);return p
  def same(a,b):assert a.read_bytes()==(h/b).read_bytes(),b
  if '--full'in sys.argv:
   a,b,c,d,e=[t/s for s in ['first','sign','raw','red','prov']]
   run([ex('eight_direction_extensions'),'six_projective_representatives.dat','seven_projective_sign_types.dat',a,2]);same(a,'eight_projective_sign_superset.dat')
   run([ex('eight_chart_isomorphism'),a,b]);same(b,'eight_sign_three.dat')
   run([ex('eight_direction_multiplicity'),b,c,30,10]);same(c,'eight_raw_30.dat')
   run([ex('eight_direction_reduce'),b,c,d,e]);same(d,'eight_reduced_30.dat');same(e,'eight_provenance_30.dat')
  st=t/'st';o=run([ex('eight_intrinsic_quad_reduce'),'eight_sign_three.dat','eight_reduced_30.dat',st],capture_output=True,text=True).stdout;same(st,'eight_intrinsic_quad_status.dat');print(o.splitlines()[-1],flush=True)
 H={};cand=0
 for l in(h/'eight_intrinsic_quad_status.dat').read_text().splitlines():
  i,status,dead,partners=map(int,l.split());assert i==len(H);H[i]=status
  if not status and partners:cand+=1
 assert Counter(H.values())=={0:126282,1:7945,2:10310,3:194,4:6466}and cand==14277
 terminal=set(i for i,w in H.items()if w);complete=0;open0=0
 for f in [*h.glob('eight_geometry_*.log'),*h.glob('eight_short_geometry_*.log')]:
  for l in f.read_text().splitlines():
   w=l.split()
   if not w or not w[0].startswith('eightr_'):continue
   if w[-1]=='NONE':terminal.add(int(w[0].split('_')[1]));complete+=1
   elif 'OPEN'in w[-1]:open0+=1
 print('PASS analytic exclusions',24915,'additional dynamic exact geometry closures by dictionary union',len(terminal)-24915,'still undocumented/incomplete',151197-len(terminal),'complete+OPEN log counts (duplicates possible)',complete,open0,flush=True)
if __name__=='__main__':main()
