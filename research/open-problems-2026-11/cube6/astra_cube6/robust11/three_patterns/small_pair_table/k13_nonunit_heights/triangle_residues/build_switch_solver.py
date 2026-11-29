from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);base=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-masked-price.cpp')
if not base.is_file():subprocess.run([sys.executable,'-B',p/'build_masked_price.py',base.with_suffix('')],check=True)
s=base.read_text();key='#include "'+str(p/'fully_forced_low.hpp')+'"';h=(p/'fully_forced_low.hpp').read_text();k0='if(!ok)continue;Nz[e]=ns;';assert k0 in h and key in s
h=h.replace(k0,'if(!ok||!Switch::pass(Pd,ns,e))continue;Nz[e]=ns;');s='#include <map>\n'+s.replace(key,'#include "'+str(p/'native_switch_parity.hpp')+'"\n'+h)
k0='nE={};north={};south={};HHall::prepare();';assert k0 in s;s=s.replace(k0,'nE={};north={};south={};Switch::setup();HHall::prepare();')
k0='if(ty==4){for(int i=0;i<7;i++)if(rr[r].c[i]==0)nE[i]++;}';assert s.count(k0)==1;s=s.replace(k0,'auto ce0=ty==2?Switch::ce(r):0u;Switch::cmask^=ce0;'+k0)
k0='if(ty==4){for(int i=0;i<7;i++)if(rr[r].c[i]==0)nE[i]--;}';assert s.count(k0)==1;s=s.replace(k0,'Switch::cmask^=ce0;'+k0)
s=s.replace('W=raw;HHall::nest=','W=raw;Switch::tests=Switch::reject=Switch::payjoins=0;HHall::nest=').replace('<<" masked-price "<<','<<" switch-cases "<<Switch::tests<<" switch-NO "<<Switch::reject<<" parity-joins "<<Switch::payjoins<<" masked-price "<<')
f=out.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-mpopcnt','-O1','-g0','--param','ggc-min-expand=8','--param','ggc-min-heapsize=4096',str(f),'-o',str(out)],check=True)
