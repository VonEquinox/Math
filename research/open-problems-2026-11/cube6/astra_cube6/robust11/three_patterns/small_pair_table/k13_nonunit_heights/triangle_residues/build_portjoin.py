from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;d=Path(sys.argv[1]);base=d.parent/(d.stem+'-flip-base')
if len(sys.argv)>2:src=Path(sys.argv[2])
else:subprocess.run([sys.executable,'-B',p/'build_fast_owner.py',base],check=True);src=base.with_suffix('.cpp')
s=src.read_text();i=s.index('namespace Quota {');s=s[:i]+'namespace PortJoin{void run(unsigned);}\n'+s[i:];i=s.index('I35 W0{},Rem{}');s=s[:i]+'#include "'+str(p/'port_join.hpp')+'"\n'+s[i:];s=s.replace('owners(0,w,root,q0);','if(!cnt[0]&&!cnt[2]&&cnt[3]<=8&&cnt[4]<=8)PortJoin::run(w);else owners(0,w,root,q0);')
f=d.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O3','-mpopcnt',str(f),'-o',str(d)],check=True)
