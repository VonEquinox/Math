"""Global final mixed orientation class: exactly one pure and one antipodal two-slot axis, seven singletons in any 9-direction original 6D section. Source atlas is now complete after non-double exclusion; this checker does not presume all pure pairs until independently proven."""
import sys,subprocess
from pathlib import Path
h=Path(__file__).resolve().parent;P=h/'nine_nondouble';O=h/'nine_one_opp';O.mkdir(exist_ok=True)
def prep():
 s=(P/'scan.cpp').read_text().replace('if(!tri&&mix!=2)return;','if(tri||mix!=1)return;');assert 'if(tri||mix!=1)' in s
 # This source uses plain integers for all tests; the enumeration itself has no large include dependencies.
 s=s.replace('#include<bits/stdc++.h>','\n'.join('#include <'+v+'>'for v in 'vector algorithm array numeric cstdint map set unordered_map iostream fstream string cstdlib cmath ctime limits cassert iterator tuple deque queue sstream cstring functional cstdio climits'.split()))
 p=O/'scan.cpp';p.write_text(s);subprocess.run(['g++','-O2','-std=c++17',p,'-o',O/'scan'],check=True)
def go(k):subprocess.run([O/'scan',P/f'ch{k}.dat',O/f'rows{k}.dat'],check=True)
def reduce():
 with (O/'allrows.dat').open('w')as f:
  for k in range(3):
   for l in (O/f'rows{k}.dat').open():f.write(l)
 subprocess.run([h/'nine_seven/reduce7',P/'charts.dat',O/'allrows.dat',O/'reduced.dat',O/'prov.dat',O/'rankcharts.dat'],check=True)
if __name__=='__main__':
 if len(sys.argv)==1:prep()
 elif sys.argv[1]=='--reduce':reduce()
 else:go(int(sys.argv[1]))
