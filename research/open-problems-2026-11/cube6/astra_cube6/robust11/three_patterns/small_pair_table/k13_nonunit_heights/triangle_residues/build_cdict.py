from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);base=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-masked-price.cpp')
if not base.is_file():subprocess.run([sys.executable,'-B',p/'build_masked_price.py',base.with_suffix('')],check=True)
s=base.read_text();z='void reps_(int at,';assert s.count(z)==1;s=s.replace(z,'#include "'+str(p/'c_signed_dictionary.hpp')+'"\n'+z)
z='if(ty==3&&(at==0||hh[at-1]!=3)&&!NegD::prepare(at))return;';assert z in s
s=s.replace(z,z+'if(ty==2&&(at==0||hh[at-1]!=2)&&!CDict::prepare(at))return;')
z='for(int j=olo;j<v.size()&&!got;j++){int r=v[j];bool ok=true;';w='for(int j=olo;j<v.size()&&!got;j++){int r=v[j];auto cp=CDict::prefix;bool act=(ty==2&&CDict::active);if(act){CDict::raws++;if(!CDict::paths[at-CDict::begin+1].count(cp*43+j+1)){CDict::killed++;continue;}}bool ok=true;'
assert s.count(z)==1;s=s.replace(z,w)
z='if(ty==3&&NegD::on)NegD::used+=delta;selected.push_back(r);';assert z in s;s=s.replace(z,'if(ty==3&&NegD::on)NegD::used+=delta;if(act)CDict::prefix=cp*43+j+1;selected.push_back(r);').replace('if(ty==3&&NegD::on)NegD::used-=delta;}','if(ty==3&&NegD::on)NegD::used-=delta;if(act)CDict::prefix=cp;}')
s=s.replace('W=raw;HHall::nest=','W=raw;CDict::calls=CDict::pass=CDict::keys=CDict::joins=CDict::raws=CDict::killed=0;HHall::nest=').replace('<<" masked-price "<<','<<" actual-32-dictionary "<<CDict::calls<<" signed-profiles "<<CDict::keys<<" dictionary-alternatives "<<CDict::raws<<" dictionary-cut "<<CDict::killed<<" masked-price "<<')
f=out.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-mpopcnt','-O1','-g0','--param','ggc-min-expand=8','--param','ggc-min-heapsize=4096',str(f),'-o',str(out)],check=True)
