from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);base=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-cube-hallfront-raw.cpp')
if not base.is_file():subprocess.run([sys.executable,'-B',p/'build_atom_hall.py',base.with_suffix('')],check=True)
s='#include <unordered_set>\n'+base.read_text();z='void reps_(int at,';assert s.count(z)==1;s=s.replace(z,'#include "'+str(p/'d_negative_quota.hpp')+'"\n'+z).replace('bool dir=ty==3||ty==4;auto const& v=dir?', 'if(ty==3&&(at==0||hh[at-1]!=3)&&!NegD::prepare(at))return;bool dir=ty==3||ty==4;auto const& v=dir?')
z='if((test?possible(true):(ty==3||HHall::pass(at+1)))){if(test)dir_pre++;';assert z in s
s=s.replace(z,'auto delta=(ty==3?NegD::key(r):0u);bool quota=(ty!=3||!NegD::on||NegD::legal[at+1].count(NegD::used+delta));if(ty==3&&NegD::on){NegD::raws++;NegD::killed+=!quota;}if(quota&&(test?possible(true):(ty==3||HHall::pass(at+1)))){if(test)dir_pre++;if(ty==3&&NegD::on)NegD::used+=delta;')
z='step_(r,-1);selected.pop_back();}\n  if(ty==4)';assert z in s;s=s.replace(z,'step_(r,-1);selected.pop_back();if(ty==3&&NegD::on)NegD::used-=delta;}\n  if(ty==4)').replace('W=raw;HHall::called=','W=raw;NegD::tested=NegD::passed=NegD::raws=NegD::killed=0;HHall::called=').replace('<<" HHall "<<HHall::called','<<" NegD "<<NegD::tested<<" D-quota "<<NegD::passed<<" alternatives "<<NegD::raws<<" pruned "<<NegD::killed<<" HHall "<<HHall::called')
f=out.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-mpopcnt','-O1','-g0','--param','ggc-min-expand=8','--param','ggc-min-heapsize=4096',str(f),'-o',str(out)],check=True)
