"""All nine-true-direction width11 originals, six triple incidences, two same-sign double slots. Original rich lines not concurrent. Inputs from nine_six_pure_rich_scan.py in temporary storage; user proofs are compact reusable generator and logs."""
from pathlib import Path
from itertools import combinations
from functools import cache
import sys,os,subprocess
h=Path(__file__).resolve().parent;D=Path('/tmp/ico9sixpure');L=h/'nine_intersect'
def reduce():
 with(D/'fullraw.dat').open('w')as out:
  for k in range(4):
   for l in(D/f'rows{k}.dat').open():
    i,t=l.split(maxsplit=1);print(int(i)*4+k,t,end='',file=out)
 e=D/'reduce';subprocess.run(['g++','-O3','-std=c++17',h/'nine_two_rich'/'reduce.cpp','-o',e],check=True);subprocess.run([e,D/'charts.dat',D/'fullraw.dat',D/'reduced.dat',D/'provenance.dat',D/'rankcharts.dat'],check=True)
def build():
 s=(h/'gale_eightP_ten.cpp').read_text().replace('ranks[256]','ranks[512]').replace('#include "eight_ten_cone.hpp"',(h/'eight_ten_cone.hpp').read_text()).replace('#include "joint_stress_hall.hpp"',(h/'joint_stress_hall.hpp').read_text().replace('needJS<=10','needJS<=11'));p=D/'phys.cpp';p.write_text(s);subprocess.run(['g++','-O3','-std=c++17','-I',h,p,'-o',D/'phys'],check=True)
def run(k,step,cap):
 s=(h/'nine_star9_full_source.py').read_text().replace("D=h/'nine_star9'","D=D0").replace("(D/'reduced.log')","(L/'sixpure_reduced.log')").replace("dest=D/f'physical_{k}.log'","dest=L/f'sixP_{k}.log'").replace("ICO_MINFAILED='10'","ICO_MINFAILED='11'").replace('/tmp/ico_9disjoint19',str(D/'phys'));a=s.index(' tr=list(combinations(');b=s.index(' hd=Path(',a);s=s[:a]+''' tr=list(combinations(range(9),3));rank={};wanted={int(l.split()[1])for l in(D/'reduced.dat').open()if int(l.split()[0])%step==k};cache={}
 for ix,l in enumerate((D/'rankcharts.dat').open()):
  if ix not in wanted:continue
  x=list(map(int,l.split()));U=tuple(sum(1<<t for t in e)for v,e in zip(x[2:],tr)if v==0);assert len(x)==86 and len(U)==6
  if U not in cache:
   A=[min(3,i.bit_count()) for i in range(512)];S=set(U)
   for m in range(512):
    if A[m]==3 and all(sum(1<<i for i in e)in S for e in combinations([j for j in range(9)if m>>j&1],3)):A[m]=2
   cache[U]=A
  rank[ix]=cache[U]
'''+s[b:];env={'D0':D,'L':L,'__file__':str(h/'nine_star9_full_source.py'),'__name__':'run0'};exec(s,env);env['main'](k,step,cap)
if __name__=='__main__':
 if len(sys.argv)==1:reduce()
 elif sys.argv[1]=='--build':build()
 else:run(*map(int,sys.argv[1:]))
