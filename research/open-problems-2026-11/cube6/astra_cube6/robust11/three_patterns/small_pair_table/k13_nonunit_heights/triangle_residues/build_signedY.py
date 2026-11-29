from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;d=Path(sys.argv[1]);base=d.parent/(d.stem+'-flip-base')
if len(sys.argv)>2:src=Path(sys.argv[2])
else:subprocess.run([sys.executable,'-B',p/'build_fast_owner.py',base],check=True);src=base.with_suffix('.cpp')
s=src.read_text();a=s.index('void lift(int t0,');s=s[:a]+'#include "'+str(p/'price_to_Y.hpp')+'"\n'+s[a:];s=s.replace('FastOwner::dispatch(val,G);','SignedY::echoose(0,cnt[4],G);');s=s.replace('QBridge::prep();readSeeds','QBridge::prep();SignedY::prep();readSeeds');s=s.replace('tabulate(min(cnt[5]>=9?6:5,cnt[5]))','tabulate(0)');s=s.replace('FastOwner::flipped=0;','SignedY::combos=SignedY::graphsN=SignedY::ytrue=0;FastOwner::flipped=0;').replace('<<" reversed-lifts "<<FastOwner::flipped','<<" nmod6 "<<SignedY::combos<<" qgraphs "<<SignedY::graphsN<<" Ysolutions "<<SignedY::ytrue');f=d.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O3','-mpopcnt',str(f),'-o',str(d)],check=True)
