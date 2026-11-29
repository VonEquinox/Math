from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-true-walsh.cpp')
if not src.is_file():subprocess.run([sys.executable,'-B',p/'build_physical_walsh.py',src.with_suffix('')],check=True)
s=src.read_text();f=p/'physical_walsh_terminal.hpp';v=f.read_text()
k='void accept(Two const&r)';assert k in v;v=v.replace(k,(p/'walsh_split_rare.hpp').read_text()+'\n'+k)
v=v.replace('struct R{Sig sg,mc;UL ids;};','struct R{Sig sg,mc;unsigned __int128 ids;};')
v=v.replace('if(P>4||b+cnt[2]>4||','if(P>4||b+cnt[2]>8||cnt[2]>7||')
v=v.replace('auto const&B=rareBank();baseAvail={};','baseAvail={};')
k='auto lb=std::lower_bound(B.begin(),B.end(),sg,[](R const&r,Sig x){return r.sg<x;});if(lb==B.end()||lb->sg!=sg)continue;bool made=false;for(;lb!=B.end()&&lb->sg==sg;lb++)';assert k in v;v=v.replace(k,'auto rg=getRare(sg);if(rg.f==rg.t)continue;bool made=false;for(auto lb=rg.f;lb!=rg.t;++lb)')
k='#include "'+str(f)+'"';assert k in s;s=s.replace(k,v)
s=s.replace('W=raw;PhyWalsh::apps=', 'W=raw;PhyWalsh::splitQueries=PhyWalsh::splitRows=0;PhyWalsh::apps=').replace('<<" direct-signed-target "<<','<<" split-rare-queries "<<PhyWalsh::splitQueries<<" split-actual-rows "<<PhyWalsh::splitRows<<" direct-signed-target "<<')
f=out.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-mpopcnt','-O0','-g0','-fno-var-tracking','--param','ggc-min-expand=3','--param','ggc-min-heapsize=2048',str(f),'-o',str(out)],check=True)
