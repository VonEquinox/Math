from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;dst=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else dst.with_name(dst.stem+'-base.cpp')
if len(sys.argv)<=2:subprocess.run([sys.executable,'-B',p/'build_signed_potential.py',src.with_suffix('')],check=True)
s=src.read_text();i=s.index('void ends(int i,int oo,int uu,PortJoin::Corpus&E,int C)');a=s.count('I7 left=ui;dori(xs,0,0,left,EV);');assert a==1
s=s[:i]+'#include "'+str(p/'binary_opposite_owner.hpp')+'"\n'+s[i:];s=s.replace('I7 left=ui;dori(xs,0,0,left,EV);','I7 left=ui;BX::start(xs,left,EV);')
f=dst.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O1','-g0','-fno-inline-functions','-mpopcnt',str(f),'-o',str(dst)],check=True)
