"""Same concrete eleven-label isomorphism method, compact rank/decoration code table. All subset ranks are in {0,1,2,3}; each incidence count is <=64 (the atlas maximum); use uint8 only for those tables, not search integers and hashes. Deque avoids transient doubling of all representative records."""
from pathlib import Path
import subprocess,sys
h=Path(__file__).resolve().parent;P=h/'nine_nondouble';e=Path('/tmp/ico9sixpure/smallIso')
def build():
 s=(h/'nine_two_rich/reduce.cpp').read_text().replace('array<int,2048>rank{}','array<uint8_t,2048>rank{}').replace('array<array<array<int,7>,11>,11>attr{}','array<array<array<uint8_t,7>,11>,11>attr{}').replace('vector<array<int,512>> ranks','vector<array<uint8_t,512>> ranks').replace('array<int,512>r{}','array<uint8_t,512>r{}').replace('vector<Tab>reps','deque<Tab>reps').replace('t.sz=N;','assert(N<=64);t.sz=N;')
 s=s.replace('#include<bits/stdc++.h>','\n'.join('#include <'+v+'>'for v in 'vector algorithm array numeric cstdint map set unordered_map iostream fstream string cstdlib cmath ctime limits cassert iterator tuple deque queue sstream cstring functional cstdio climits'.split()));p=e.with_suffix('.cpp');p.write_text(s);subprocess.run(['g++','-O2','-std=c++17',p,'-o',e],check=True)
def run(di):
 O=h/di;raw=O/'allrows.dat'
 subprocess.run([e,P/'charts.dat',raw,O/'reduced.dat',O/'prov.dat',O/'rankcharts.dat'],check=True)
if __name__=='__main__':
 if len(sys.argv)==1:build()
 else:run(sys.argv[1])
