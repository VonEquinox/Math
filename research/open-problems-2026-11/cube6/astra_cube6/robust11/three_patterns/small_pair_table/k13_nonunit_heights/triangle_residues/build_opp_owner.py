from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;dst=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else dst.with_name(dst.stem+'-base.cpp')
if len(sys.argv)<=2:subprocess.run([sys.executable,'-B',p/'build_general_degree_meet.py',src.with_suffix('')],check=True)
s=src.read_text();j=s.index('void dori(Deck const&xs,');s=s[:j]+'#include "'+str(p/'opp_owner_bound.hpp')+'"\n'+s[j:]
s=s.replace('int last,I7&left,vector<int>const&E){if(got)return;','int last,I7&left,vector<int>const&E,PJoint::C3 port){if(got||!OB::may(port,xs,at,left))return;')
s=s.replace('if(!Tight41::test(rrD,E,exrows))return;','if(b<=4?!Tight41::ok(port):!Tight41::test(rrD,E,exrows))return;')
s=s.replace('==t?i:0,left,E);','==t?i:0,left,E,PJoint::plus(port,{OB::edge[t][i],0}));').replace('dori(xs,0,0,left,EV);','dori(xs,0,0,left,EV,OB::start(EV,xs));')
s=s.replace('FastOwner::DI::scans=FastOwner::DI::hits=','FastOwner::DI::OB::looked=FastOwner::DI::OB::allowed=FastOwner::DI::scans=FastOwner::DI::hits=').replace('<<" native-D-join "<<','<<" opp-suffix "<<FastOwner::DI::OB::allowed<<"/"<<FastOwner::DI::OB::looked<<" native-D-join "<<')
f=dst.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O1','-g0','-mpopcnt',str(f),'-o',str(dst)],check=True)
