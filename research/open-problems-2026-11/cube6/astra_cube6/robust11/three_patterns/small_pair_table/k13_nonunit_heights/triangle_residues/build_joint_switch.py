from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);base=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-native-switch.cpp')
if not base.is_file():subprocess.run([sys.executable,'-B',p/'build_switch_solver.py',base.with_suffix('')],check=True)
s=base.read_text();a='#include "'+str(p/'d_negative_quota.hpp')+'"';assert a in s;s=s.replace(a,'#include "'+str(p/'joint_rare_switch.hpp')+'"\n'+a)
a='HHall::prepare();if(!HHall::pass(0))return;';assert s.count(a)==1;s=s.replace(a,'HHall::prepare();if(!HHall::pass(0)||!JointSwitch::ok())return;')
s=s.replace('W=raw;Switch::tests=','W=raw;JointSwitch::asks=JointSwitch::killed=JointSwitch::signhit=JointSwitch::porthit=0;Switch::tests=').replace('<<" switch-cases "<<','<<" switch-before-orientation "<<JointSwitch::asks<<" early-cut "<<JointSwitch::killed<<" sig-matches "<<JointSwitch::signhit<<" port-dist "<<JointSwitch::porthit<<" switch-cases "<<');f=out.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-mpopcnt','-O1','-g0','--param','ggc-min-expand=8','--param','ggc-min-heapsize=4096',str(f),'-o',str(out)],check=True)
