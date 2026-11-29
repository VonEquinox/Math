from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;Z=(p/'zero_triangle.hpp').read_text()
# Start the codegree solver with ni already specified; replace direct (known41) closure by an exactly enumerated 41 degree tuple.
a=Z.index('void exact(){');b=Z.index('void up(',a);s=Z[a:b];aa=s.index(' int Y=cnt[5];');bb=s.index('assert(accumulate(ni.begin()',aa)
old=s[aa:bb]
s=s[:aa]+''' int Y=cnt[5];I7 da;for(int i=0;i<7;i++)da[i]=5*(dl[i]+3*ni[i])-(sl+3*Y);'''+s[bb:]
s=s.replace('void exact(){','void exact(){').replace('int bo=b;b=0;','int bo=b;');Z=Z[:a]+s+Z[b:]
a=Z.index('void up(');Z=Z[:a]+'''void unknown41(){I7 g=baseU;for(int t=0;t<35;t++)for(int i:tc[t])g[i]+=TT[t];int Y=cnt[5];auto scan=[&](auto&&self,int i,int remain)->void{if(got)return;if(i==7){if(!remain)exact();return;}int v=g[i]+13*k-8*z-3*Y+2*b;for(int o=0;o<=std::min(b,remain);o++){int u=v-2*o;if(u<0||u>3*Y||u%3)continue;ni[i]=u/3;self(self,i+1,remain-o);}};scan(scan,0,2*b);}
}\n'''
src='#include <sstream>\n#define main old_unused_zero_main\n#include "'+str(p.parent/'native_layers/atoms_parity.cpp')+'"\n#undef main\n'+Z+'\n'+(p/'reverse_zero_body.hpp').read_text()
dst=Path(sys.argv[1]);f=dst.with_suffix('.cpp');f.write_text(src);subprocess.run(['g++','-std=c++17','-O3','-mpopcnt',str(f),'-o',str(dst)],check=True)
