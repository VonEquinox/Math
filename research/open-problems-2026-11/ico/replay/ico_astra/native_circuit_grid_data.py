"""Every true-original positive circuit maps in any rank-one contraction to ONE on-plane minimal atom or the unique edge between TWO opposite-shore atoms whose combined support equals the original circuit. For rank r small circuit e, the contracted barycentric fiber in simplex[e] has dimension 0 or 1 and contains e in relative interior. Recover graph for every signed representative then keep *same* chosen 30 native circuit marks across all source axes."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
from nearfull_frozen_snapshot import now
h=Path(__file__).resolve().parent
def go():
 R=now();cuts=[]
 for n in ['eight_virtual_nearfull.dat','eight_virtual_nearfull_alternate.dat']:cuts.append({int(t[0])for l in(h/n).open()if(t:=l.split())and int(t[1])})
 R-=set.intersection(*cuts);src=(h/'eight_axis_complete3.cpp').read_text();src=src.replace('assert(ac==5);','assert(ac==6);set<int>want;{ifstream fi(av[4]);int ix;while(fi>>ix)want.insert(ix);}').replace('ofstream out(av[4]);','ofstream out(av[5]);').replace('assert(ci==cj&&z==zj&&m==mm&&N==nj&&h==hj);','assert(ci==cj&&z==zj&&m==mm&&N==nj&&h==hj);if(!want.count(ix))continue;').replace('vector<int>cc;for(int i=0;i<N;i++){int x;f>>x;','vector<int>cc,orig;for(int i=0;i<N;i++){int x;f>>x;orig.push_back(x);')
 a=src.index('for(int ax=0;ax<8;ax++)');b=src.index('auto test=',a);g=src[a:b].replace('int cap=0,dt','vector<pair<int,int>>ic;int cap=0,dt').replace('++z[1+(g[i]<0?0:sg[i])],cap++;','++z[1+(g[i]<0?0:sg[i])],cap++,ic.emplace_back(1<<i,g[i]<0?0:sg[i]);').replace('z[1+side]++;cap++;}}','z[1+side]++;cap++;ic.emplace_back((1<<i)|(1<<j),side);}}').replace('z[1+side]++;cap++;}assert','z[1+side]++;cap++;ic.emplace_back((1<<i)|(1<<j)|(1<<k),side);}assert')
 src=src[:a]+'''out<<ix<<" "<<N;for(int x:orig)out<<" "<<x;out<<"\\n";'''+g+'''
 assert(cap==ic.size());vector<int>sidecap[3];for(auto [m,s]:ic)sidecap[1+s].push_back(m);out<<z[0]<<" "<<z[1]<<" "<<z[2];int direct=0;for(int e:orig){int cnt[3]={},id[3]={};for(int s=0;s<3;s++)for(int i=0;i<sidecap[s].size();i++)if(!(sidecap[s][i]&~e))cnt[s]++,id[s]=i;if(cnt[1]){assert(cnt[1]==1&&cnt[0]+cnt[2]==0&&sidecap[1][id[1]]==e);out<<" "<<-1<<" "<<id[1];direct++;}else{assert(cnt[0]==1&&cnt[2]==1&&(sidecap[0][id[0]]|sidecap[2][id[2]])==e);out<<" "<<id[0]<<" "<<id[2];}}assert(direct==z[1]);out<<"\\n";}
 rows++;}cout<<"PASS input source-to-native crossing graph: explicit all original supports and true unique source row/column pair, support union checked. Active raw records "<<rows<<" canonical ids "<<want.size()<<endl;}
 '''
 (h/'eight_native_circuit_grid.cpp').write_text(src);f=h/'eight_grid_focus_ids.dat';f.write_text(' '.join(map(str,sorted(R)))+'\n')
 with TemporaryDirectory()as tmp:
  e=Path(tmp)/'g';subprocess.run(['g++','-O3','-std=c++17',h/'eight_native_circuit_grid.cpp','-o',e],check=True);subprocess.run([e,h/'eight_sign_three.dat',h/'eight_raw_30.dat',h/'eight_provenance_30.dat',f,h/'eight_native_circuit_grid.dat'],check=True)
if __name__=='__main__':go()
