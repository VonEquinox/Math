from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);base=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-mobius-raw.cpp')
if not base.is_file():subprocess.run([sys.executable,'-B',p/'build_reconstruct_y.py',base.with_suffix('')],check=True)
s=(p/'actual_w_reconstruction.hpp').read_text().replace('void lifts_(','#include "'+str(p/'marked_native_margins.hpp')+'"\nvoid lifts_(').replace('place(0,0,H);return;', 'startmarked(H);return;').replace('W=raw;lifts=', 'W=raw;marks_q=marks_yes=dir_pre=0;lifts=').replace('<<" fixed-high "<<high','<<" decorated "<<marks_q<<" margin-pass "<<marks_yes<<" dirs-pass "<<dir_pre<<" fixed-high "<<high')
src=base.read_text().replace('#include "'+str(p/'actual_w_reconstruction.hpp')+'"',s);f=out.with_suffix('.cpp');f.write_text(src);opt=sys.argv[3]if len(sys.argv)>3 else'-O1';subprocess.run(['g++','-g0','-mpopcnt','-std=c++17',opt,'--param','ggc-min-expand=8','--param','ggc-min-heapsize=4096',str(f),'-o',str(out)],check=True)
