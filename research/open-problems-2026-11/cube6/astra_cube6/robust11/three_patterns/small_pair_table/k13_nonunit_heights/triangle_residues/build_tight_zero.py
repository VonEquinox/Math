from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;d=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else d.with_name(d.stem+'-base.cpp')
if len(sys.argv)<=2:subprocess.run([sys.executable,'-B',p/'build_priced_zero.py',src.with_suffix('')],check=True)
s=src.read_text();a=s.index('namespace ZeroY {');s=s[:a]+'#include "'+str(p/'exact41_pair.hpp')+'"\n'+s[a:];s=s.replace('if(PJoint::test(hrows,emp,emp))exact();','if(Tight41::test(hrows,emp,emp))exact();').replace('PJoint::memo.clear();','Tight41::tests=Tight41::pass=0;PJoint::memo.clear();').replace('<<" paired-low "<<PJoint::pass','<<" exact41 "<<Tight41::pass<<"/"<<Tight41::tests<<" paired-low "<<PJoint::pass');assert 'if(Tight41::test(hrows,emp,emp))exact();'in s
f=d.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O3','-mpopcnt',str(f),'-o',str(d)],check=True)
