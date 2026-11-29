from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);base=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-starline-raw.cpp')
if not base.is_file():subprocess.run([sys.executable,'-B',p/'build_native_margins.py',base.with_suffix('')],check=True)
s=base.read_text().replace('void lifts_(', '#include "'+str(p/'mark_cap_range.hpp')+'"\nvoid lifts_(').replace('startmarked(H);return;','joint_start(H);return;').replace('W=raw;marks_q=', 'W=raw;pre_nodes=pre_no=untyped=coloured=0;marks_q=').replace('<<" decorated "<<marks_q','<<" marginal-nodes "<<pre_nodes<<" marginal-cuts "<<pre_no<<" Z-candidates "<<untyped<<" coloured "<<coloured<<" decorated "<<marks_q')
f=out.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-mpopcnt','-O1','-g0','--param','ggc-min-expand=8','--param','ggc-min-heapsize=4096',str(f),'-o',str(out)],check=True)

