from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;d=Path(sys.argv[1]);z=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-binary-native.cpp')
s=z.read_text();a=s.index('int main(int ac,char**av)');s=s[:a]+'#include "'+str(p/'lean_price_front.hpp')+'"\n'+r'''int main(){init();leanprep();preSwap();WFront::pre();SFront::preG();cout<<"READY OWNERSTREAM"<<endl;while(cin>>name>>k>>h){for(int&i:cnt)cin>>i;for(int&v:WFront::row)cin>>v;assert(cin);WFront::run();}return 0;}'''
f=d.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-g0','-O1','-mpopcnt','--param','ggc-min-expand=12','--param','ggc-min-heapsize=4096',str(f),'-o',str(d)],check=True)
