from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;d=Path(sys.argv[1]);src=Path(sys.argv[2]);s=src.read_text();i=s.index('void ends(int i,int oo,int uu,PortJoin::Corpus&E,int C)');s=s[:i]+'#include "'+str(p/'degree_opposite_exact.hpp')+'"\n'+s[i:]
a='auto p=dic.find(code(m));if(p==dic.end())continue;hits++;for(auto const&ed:g.x){std::vector<int> EV;for(int k=0;k<cnt[4];k++)EV.push_back(ed.a[k]);for(auto const&xs:p->second){I7 left=ui;BX::start(xs,left,EV);if(got)return;}}'
assert a in s
b='if(cnt[5]<=4){for(auto const&ed:g.x){std::vector<int> EV;for(int k=0;k<cnt[4];k++)EV.push_back(ed.a[k]);XG::run(m,EV);if(got)return;}}else{'+a+'}';s=s.replace(a,b).replace('if(Rem!=old||dt!=cnt[3]){dic.clear();','if(cnt[5]>4&&(Rem!=old||dt!=cnt[3])){dic.clear();')
# New counters appended before the final term, old schema unchanged.
if '" actual-oriented "'in s:s=s.replace('" actual-oriented "','" XG-tries "<<FastOwner::DI::XG::trials<<" XG-degree-shadows "<<FastOwner::DI::XG::shadows<<" XG-graphs "<<FastOwner::DI::XG::graphsDone<<" XG-partitions "<<FastOwner::DI::XG::ownersDone<<" actual-oriented "')
f=d.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O1','-g0','-mpopcnt','--param','ggc-min-expand=10','--param','ggc-min-heapsize=4096',str(f),'-o',str(d)],check=True)
