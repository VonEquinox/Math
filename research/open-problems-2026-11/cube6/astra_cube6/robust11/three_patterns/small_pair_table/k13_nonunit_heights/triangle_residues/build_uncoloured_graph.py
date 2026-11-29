from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);base=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-joint-switch.cpp')
if not base.is_file():subprocess.run([sys.executable,'-B',p/'build_joint_switch.py',base.with_suffix('')],check=True)
s=base.read_text();a='void zmark(int rem,int lo';assert s.count(a)==1;s=s.replace(a,'#include "'+str(p/'uncoloured_rare_matching.hpp')+'"\n'+a)
a='MT.clear();TS.clear();zcolour(0,cnt[4],G);return;';assert s.count(a)==1;s=s.replace(a,'MT.clear();TS.clear();if(!Uncolored::colors(G))zcolour(0,cnt[4],G);return;')
s=s.replace('W=raw;JointSwitch::asks=','W=raw;Uncolored::tries=Uncolored::miss=Uncolored::elig=Uncolored::lists=0;JointSwitch::asks=').replace('<<" switch-before-orientation "<<','<<" uncoloured-eligible "<<Uncolored::tries<<" all-colourings-cut "<<Uncolored::miss<<" valid-colours "<<Uncolored::elig<<" all-221-degrees "<<Uncolored::lists<<" switch-before-orientation "<<')
f=out.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-mpopcnt','-O1','-g0','--param','ggc-min-expand=8','--param','ggc-min-heapsize=4096',str(f),'-o',str(out)],check=True)
