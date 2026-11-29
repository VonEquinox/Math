"""Use portable native primitive helpers, but the new W route completely bypasses signed B/E->Y guessing; build source from the supplied root on demand."""
from pathlib import Path
import sys,subprocess,tempfile
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-affine-y-signed.cpp')
if not src.is_file():subprocess.run([sys.executable,'-B',p/'build_affine_y.py',src.with_suffix(''),'signed'],check=True)
s=src.read_text();s=s[:s.index('int main(int ac,char**av)')]+'#include "'+str(p/'actual_w_reconstruction.hpp')+'"\nint main(){init();leanprep();preSwap();WReal::prep();std::cout<<"READY OWNERSTREAM"<<std::endl;while(std::cin>>name>>k>>h){for(int&i:cnt)cin>>i;for(int&v:WReal::raw)cin>>v;assert(cin);WReal::run();}return 0;}';f=out.with_suffix('.cpp');f.write_text(s);opt=sys.argv[3]if len(sys.argv)>3 else'-O1';subprocess.run(['g++','-g0','-mpopcnt','-std=c++17',opt,'--param','ggc-min-expand=8','--param','ggc-min-heapsize=4096',str(f),'-o',str(out)],check=True)
