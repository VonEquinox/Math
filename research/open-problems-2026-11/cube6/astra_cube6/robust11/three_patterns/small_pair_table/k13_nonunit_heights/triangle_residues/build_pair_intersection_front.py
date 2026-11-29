from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);key=sys.argv[2]if len(sys.argv)>2 else'signed';s=(p/'lean_signed_native.cpp').read_text().replace('namespace SFront{','#include "'+str(p/'pair_incidence_front.hpp')+'"\nnamespace SFront{');a='FastOwner::DI::run();}';b='PQ::run();}';assert s.count(a)==1;s=s.replace(a,b)
for k in ('derive_native_check.hpp','all_opposite_graphs.hpp','binary_opposite_owner.hpp','degree_opposite_exact.hpp'):s=s.replace('"'+k+'"','"'+str(p/k)+'"')
s=s.replace('<<" graph-table-requests "','<<" price-fronts "<<PQ::fronts<<" price-fallback "<<PQ::old<<" actual-fixed "<<PQ::fixed<<" integer-price "<<PQ::invA<<" price-graphs "<<PQ::allgraphs<<" singleton-feasible "<<PQ::reeligible<<" pair-margin-feasible "<<PQ::hallq<<" actual-ownings "<<PQ::otr<<" graph-table-requests "')
if key=='raw':
 f=(p/'lean_price_front.hpp').read_text().replace('FastOwner::DI::run();','PQ::run();')
 s=s[:s.index('int main(int ac,char**av)')]+f+'\nint main(){init();leanprep();preSwap();WFront::pre();SFront::preG();std::cout<<"READY OWNERSTREAM"<<std::endl;while(cin>>name>>k>>h){for(int&i:cnt)cin>>i;for(int&v:WFront::row)cin>>v;assert(cin);WFront::run();}return 0;}'
f=out.with_suffix('.cpp');f.write_text(s);opt=sys.argv[3]if len(sys.argv)>3 else'-O1';subprocess.run(['g++','-g0','-mpopcnt','-std=c++17',opt,'--param','ggc-min-expand=8','--param','ggc-min-heapsize=4096',str(f),'-o',str(out)],check=True)
