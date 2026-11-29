from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;d=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else d.with_name(d.stem+'-base.cpp')
if len(sys.argv)<=2:subprocess.run([sys.executable,'-B',p/'build_general_owner.py',src.with_suffix('')],check=True)
s=src.read_text();a=s.index('void rare(int ty,int lo,int n,C3 v,');s=s[:a]+'#include "'+str(p/'reverse41_ports.hpp')+'"\n'+s[a:];s=s.replace('else pick41(0,b,v,G);','else if(b>=2&&cnt[3]<=4||b>=4)R41::run(v);else pick41(0,b,v,G);');s=s.replace('OF::forty=OF::du=','OF::R41::oplans=OF::forty=OF::du=').replace('<<" its41 "<<OF::forty','<<" reverse-degree-graphs "<<OF::R41::oplans<<" its41 "<<OF::forty');f=d.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O3','-mpopcnt',str(f),'-o',str(d)],check=True)
