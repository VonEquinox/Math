from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);base=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-n41fixed-raw.cpp')
if not base.is_file():subprocess.run([sys.executable,'-B',p/'build_fixed_n41.py',base.with_suffix('')],check=True)
s=base.read_text();z='void reps_(int at,';assert z in s;s=s.replace(z,'#include "'+str(p/'high_native_hall.hpp')+'"\n'+z).replace('if(!test||possible(true)){if(test)dir_pre++;','if((test?possible(true):(ty==3||HHall::pass(at+1)))){if(test)dir_pre++;').replace('nE={};north={};south={};if(Fixm::active()','nE={};north={};south={};HHall::prepare();if(Fixm::active()').replace('W=raw;Fixm::tried=','W=raw;HHall::called=HHall::passed=0;Fixm::tried=').replace('<<" fixed-n41 "<<Fixm::tried','<<" HHall "<<HHall::called<<" qualified "<<HHall::passed<<" fixed-n41 "<<Fixm::tried')
f=out.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-mpopcnt','-O1','-g0','--param','ggc-min-expand=8','--param','ggc-min-heapsize=4096',str(f),'-o',str(out)],check=True)

