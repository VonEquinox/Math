from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);base=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-jointmark-raw.cpp')
if not base.is_file():subprocess.run([sys.executable,'-B',p/'build_joint_marks.py',base.with_suffix('')],check=True)
s=base.read_text();orig='#include "'+str(p/'marked_native_margins.hpp')+'"';assert orig in s
m=(p/'marked_native_margins.hpp').read_text().replace('bool possible(bool exact){','\n#include "'+str(p/'fully_forced_low.hpp')+'"\nbool possible(bool exact){if(exact&&Fixm::active())return Fixm::prepare();').replace('nE={};north={};south={};reps_(0,0,G);','nE={};north={};south={};if(Fixm::active()&&(hh.empty()||hh[0]==3)&&!Fixm::prepare())return;reps_(0,0,G);')
s=s.replace(orig,m);s=s.replace('void aftero(){','namespace Fixm{bool active();void after();}\nvoid aftero(){').replace('if((k-h)%5==0&&P<5){int sum=0;', 'if(Fixm::active()){Fixm::after();return;}if((k-h)%5==0&&P<5){int sum=0;')
s=s.replace('W=raw;pre_nodes=','W=raw;Fixm::tried=Fixm::pass=0;pre_nodes=').replace('<<" decorated "<<marks_q','<<" fixed-n41 "<<Fixm::tried<<" good-n41 "<<Fixm::pass<<" decorated "<<marks_q')
f=out.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-mpopcnt','-O1','-g0','--param','ggc-min-expand=8','--param','ggc-min-heapsize=4096',str(f),'-o',str(out)],check=True)
