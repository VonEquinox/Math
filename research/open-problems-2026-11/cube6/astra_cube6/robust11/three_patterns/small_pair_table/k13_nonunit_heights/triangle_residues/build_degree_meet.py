from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;dst=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else dst.with_name(dst.stem+'-base.cpp')
if len(sys.argv)<=2:subprocess.run([sys.executable,'-B',p/'build_track41.py',src.with_suffix('')],check=True)
h=(p/'fast_owner_pair.hpp').read_text().replace('void chooseD(int lo,int n','void chooseDOld(int lo,int n').replace('chooseD(t,n-1,H);','chooseDOld(t,n-1,H);');k=h.index('std::vector<int> yprefix;');h=h[:k]+'#include "'+str(p/'D_degree_intersection.hpp')+'"\n'+h[k:];s=src.read_text().replace('#include "'+str(p/'fast_owner_pair.hpp')+'"',h).replace('FastOwner::flipped=0;','FastOwner::DI::scans=FastOwner::DI::hits=FastOwner::DI::physical=FastOwner::flipped=0;').replace('<<" reversed-lifts "<<FastOwner::flipped','<<" native-D-join "<<FastOwner::DI::hits<<" trueD-decks "<<FastOwner::DI::scans<<" true-price "<<FastOwner::DI::physical<<" reversed-lifts "<<FastOwner::flipped')
f=dst.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O1','-mpopcnt',str(f),'-o',str(dst)],check=True)
