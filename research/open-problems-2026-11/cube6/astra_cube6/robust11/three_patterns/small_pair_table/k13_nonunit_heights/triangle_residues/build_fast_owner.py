from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;d=Path(sys.argv[1]);base=d.parent/(d.stem+'-quotient-base')
if len(sys.argv)>2:src=Path(sys.argv[2])
else:subprocess.run([sys.executable,'-B',p/'build_quotient.py',base],check=True);src=base.with_suffix('.cpp')
s=src.read_text();a=s.index('void chooseD(int lo,int n){');b=s.index('void lift(int t0',a);s=s[:a]+'#include "'+str(p/'fast_owner_pair.hpp')+'"\n'+s[b:];s=s.replace('chooseE(0,cnt[4],val);','FastOwner::dispatch(val,G);').replace('ww=ne=ny=nd=ew=et=semivalid','FastOwner::flipped=0;ww=ne=ny=nd=ew=et=semivalid').replace('<<" Eframes "<<ne','<<" reversed-lifts "<<FastOwner::flipped<<" Eframes "<<ne');f=d.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O3','-mpopcnt',str(f),'-o',str(d)],check=True)
