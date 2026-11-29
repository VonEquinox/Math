from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;d=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else p/'lean_signed_native.cpp';s=src.read_text();h=(p/'all_opposite_graphs.hpp').read_text();tag='assert(!p);XG::left=ui;';assert tag in h;h=h.replace(tag,'assert(!p);if(!EarlyX::test(m,E,y))continue;XG::left=ui;')
import re
s,n=re.subn(r'#include "[^"]*all_opposite_graphs.hpp"',lambda x:'#include "'+str(p/'cut_before_owner.hpp')+'"\n'+h,s);assert n==1
# Source may be the stand-alone release (relative includes) or a generated root-layer version.
for f in ('binary_opposite_owner.hpp','degree_opposite_exact.hpp','derive_native_check.hpp','lean_price_front.hpp'):s=s.replace('#include "'+f+'"','#include "'+str(p/f)+'"')
s=s.replace('" graph-table-requests "','\" pre-D-cut-tables \"<<FastOwner::DI::EarlyX::genuineX<<\" pre-D-quota \"<<FastOwner::DI::EarlyX::degreepass<<\" pre-D-pair-bounds \"<<FastOwner::DI::EarlyX::capass<<\" graph-table-requests \"');q=d.with_suffix('.cpp');q.write_text(s);subprocess.run(['g++','-std=c++17','-O1','-g0','-mpopcnt','--param','ggc-min-expand=8','--param','ggc-min-heapsize=4096',str(q),'-o',str(d)],check=True)
