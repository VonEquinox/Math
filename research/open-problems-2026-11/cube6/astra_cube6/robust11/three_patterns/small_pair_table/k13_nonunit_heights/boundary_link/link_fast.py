"""Build a separate LOW with the exact old Walsh recovery but a different topological boundary reconstruction. Leaves frozen solvers unchanged."""
from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;T=p.parent/'transport9';s=(T/'make.py').read_text();s=s[:s.index('out=Path(sys.argv[1]);')];V={'__file__':str(T/'make.py')};exec(s,V);src=V['s']
src=src.replace('void endpair(u32 Pmask){',f'#include "{p/"link_boundary.hpp"}"\nvoid endpair(u32 Pmask){{')
start=src.index('int m=Cn-td[r],par=0;');end=src.index('\nvoid pairgen',start);old=src[start:end];assert old.endswith('A);}')
src=src[:start]+'''auto call=[](I35 const&t){Tm=t;terminal();};LinkBound::Engine<decltype(call)> enumerate{call};enumerate.run(td,Cn,A,TAmax);}'''+src[end:]
# Trim bits/stdc++.h duplicate expansion in this restrictive shared environment is not necessary for proof.
out=Path(sys.argv[1]);cc=out.with_suffix('.cpp');cc.write_text(src);subprocess.run(['g++','-std=c++17','-O2','--param','ggc-min-expand=12','--param','ggc-min-heapsize=4096',str(cc),'-o',str(out)],check=True)
