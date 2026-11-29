from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;d=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else d.with_name(d.stem+'-base.cpp')
if len(sys.argv)<=2:subprocess.run([sys.executable,'-B',p/'build_reverse_zero_joint.py',src.with_suffix('')],check=True)
s=src.read_text();a=s.index('void lift(int ix,int n,');s=s[:a]+'#include "'+str(p/'owner_first.hpp')+'"\n'+s[a:];s=s.replace('lifts++;rem=combined;owners(4,0,cnt[4],G);','lifts++;rem=combined;OF::start(G);').replace('frames=lifts=partitions=physical=','OF::forty=OF::du=OF::decksD=OF::estate=OF::actual=0;frames=lifts=partitions=physical=').replace('<<" partitions "<<partitions','<<" its41 "<<OF::forty<<" ownerslike "<<OF::du<<" triplesD "<<OF::decksD<<" Epartial "<<OF::estate<<" exact-high "<<OF::actual<<" partitions "<<partitions')
# ZeroY::unknown41 is called with all 41 already fixed. It must NOT charge their pair correction twice in the final zero-degree pass.
s=s.replace('if(PJoint::test(hrows,emp,emp))exact();','exact();')
f=d.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O3','-mpopcnt',str(f),'-o',str(d)],check=True)
