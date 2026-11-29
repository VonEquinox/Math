from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;d=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else d.with_name(d.stem+'-base.cpp')
if len(sys.argv)<=2:subprocess.run([sys.executable,'-B',p/'build_portjoin.py',src.with_suffix('')],check=True)
s=src.read_text();a=s.index('namespace PortJoin{void run(unsigned);}') if 'namespace PortJoin{void run(unsigned);}'in s else s.index('namespace QL')
s=s[:a]+'#include "'+str(p/'exact41_pair.hpp')+'"\n'+s[a:]
s=s.replace('if(!PJoint::test(rows,high,omit))return;', 'if(!Tight41::test(rows,high,omit))return;').replace('PJoint::memo.clear();','Tight41::tests=Tight41::pass=0;PJoint::memo.clear();').replace('<<" signed-pair "<<PJoint::pass','<<" exact41 "<<Tight41::pass<<"/"<<Tight41::tests<<" signed-pair "<<PJoint::pass')
f=d.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O3','-mpopcnt',str(f),'-o',str(d)],check=True)
