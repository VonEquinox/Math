from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;n=p.parent/'native_layers';s=(n/'atoms_parity.cpp').read_text().split('int largerY=')[0]
s=s.replace('#include <random>','#include <random>\n#include <sstream>')
a=s.index('ifstream fin(file,ios::binary);');b=s.index('mt19937_64 rng',a);s=s[:a]+s[b:]
# No need to materialize 5040 copies of 462 normals; all symmetry is ordinary permutations of the 35 triples.
a=s.index('I7 G{0,1,2,3,4,5,6};do{array<unsigned short,462>');b=s.index('void add(',a);s=s[:a]+'for(int i=0;i<5040;i++)rootG.push_back(i);}\n'+s[b:]
a=s.index(' for(int h=0;h<35;h++){B v;');b=s.index(' for(int j=0;j<462;j++){auto&t=rr[j];',a)
s=s[:a]+''' I7 G{0,1,2,3,4,5,6};do{array<int,35>m;for(int t=0;t<35;t++){int w=0;for(int i:tc[t])w|=1<<G[i];m[t]=ids.at(w);}trmap.push_back(m);}while(next_permutation(G.begin(),G.end()));assert(trmap.size()==5040);
'''+s[b:]
tail=(p/'reverse_tail.hpp').read_text().replace("orientAll(0,0);atom.resize(save)","Joint::run();atom.resize(save)").replace("preSwap();readSeeds", "preSwap();Joint::prep();readSeeds").replace("ww=ne=ny=nd=ew=et=semivalid", "Joint::tot=Joint::filter3=Joint::spanpass=Joint::mitm=0;ww=ne=ny=nd=ew=et=semivalid").replace('<<" marginal "<<semivalid<<" parity "<<parpass','<<" raw frames "<<Joint::tot<<" mod3 "<<Joint::filter3<<" span "<<Joint::spanpass<<" parity "<<Joint::mitm');
s+='#include "'+str(p/'orientation_xor.hpp')+'"'+chr(10)+tail
out=Path(sys.argv[1]);f=out.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O2','-fno-rtti','-fno-exceptions','--param','ggc-min-expand=15','--param','ggc-min-heapsize=2048',str(f),'-o',str(out)],check=True)
