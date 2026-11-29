from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-uncoloured-graph.cpp')
if not src.is_file():subprocess.run([sys.executable,'-B',p/'build_uncoloured_graph.py',src.with_suffix('')],check=True)
s=src.read_text();pat='void zfives(int at,int lo';assert s.count(pat)==1;s=s.replace(pat,'#include "'+str(p/'mitm_true_marks.hpp')+'"\n'+pat);pat='if(at==cnt[0]){zm.clear();zmark(cnt[3]+cnt[4],0,G);';assert s.count(pat)==1;s=s.replace(pat,'if(at==cnt[0]){zm.clear();if(!MITM::run(G))zmark(cnt[3]+cnt[4],0,G);')
s=s.replace('W=raw;Uncolored::tries=','W=raw;MITM::jobs=MITM::pairs=MITM::cycles=MITM::keep=0;Uncolored::tries=').replace('<<" uncoloured-eligible "<<','<<" true-two-halves "<<MITM::jobs<<" mod5-joins "<<MITM::pairs<<" modulo-exact-relabel "<<MITM::cycles<<" true-margins "<<MITM::keep<<" uncoloured-eligible "<<')
f=out.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-mpopcnt','-O1','-g0','--param','ggc-min-expand=8','--param','ggc-min-heapsize=4096',str(f),'-o',str(out)],check=True)
