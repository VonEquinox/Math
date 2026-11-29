"""Generate a faster-but-weaker-symmetry alternate decoder that enumerates S7 orbits of rare distinguished triples BEFORE choosing any actual oriented normals."""
from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'rare_decode.cpp').read_text()
i=s.index('void checkleaf(');s=s[:i]+'''vector<pair<int,int>> atom;vector<int>arow[7][35];vector<array<int,35>>trmap;vector<int>orderAtoms;
void orientAll(int i,int last){
 if(i==(int)atom.size()){orientZ(0,0);return;}
 auto [ty,t]=atom[i];auto const &ls=t<0?fam[ty]:arow[ty][t];
 for(int k=(i&&atom[i]==atom[i-1]?last:0);k<(int)ls.size();k++){int j=ls[k];selected.push_back(j);add(j,1);orientAll(i+1,k);add(j,-1);selected.pop_back();if(got)return;}
}
void preAtoms(){
 map<int,int>ids;for(int t=0;t<35;t++)ids[(1<<tc[t][0])|(1<<tc[t][1])|(1<<tc[t][2])]=t;
 for(int h=0;h<35;h++){B v;v.fill(1);for(int j:tc[h])v[j]=0;v[tc[h][0]]=-2;int j=idx.at(v);assert(rr[j].type==3);for(int g0=0;g0<5040;g0++){if(!h)trmap.emplace_back();int w=0;for(int k=0;k<7;k++)if(rr[act[g0][j]].c[k]<=0)w|=1<<k;trmap[g0][h]=ids.at(w);}}
 for(int j=0;j<462;j++){auto&t=rr[j];if(t.type==2||t.type==0||t.type==1||t.type==6||t.type==5){if(t.type!=5)assert(gg[j]==0&&code(t.T)==0);continue;}int w=0;for(int i=0;i<7;i++)if(t.c[i]<=0)w|=1<<i;int m=ids.at(w),a=t.type==3?-1:2;arow[t.type][m].push_back(j);I35 v=t.T;v[m]-=a;assert(code(v)==0&&gg[j]==U64(a)*g[m]);}
 for(int t:{3,4})for(auto &L:arow[t])assert(L.size()==3);
}
''' +s[i:]
s=s.replace('orientZ(0,0);if(got)return;}}','orientAll(0,0);if(got)return;}}')
i=s.index('void controltest()')
s=s[:i]+'''void atomdfs(int i,vector<int>const&G){if(i==(int)orderAtoms.size()){seen++;I35 t;t.fill(-k);U64 hsh=0;for(auto [ty,v]:atom){int a=ty==3?-1:2;t[v]+=a;hsh+=U64(a)*g[v];}int old=atom.size();for(int j=0;j<cnt[2];j++)atom.push_back({2,-1});for(int j=0;j<cnt[0];j++)atom.push_back({0,-1});targets(0,T,code(t),-hsh);atom.resize(old);return;}
 int ty=orderAtoms[i],st=i&&ty==orderAtoms[i-1]?atom.back().second:0;for(int t=st;t<35;t++){bool ok=true;for(int x:G)if(trmap[x][t]<t){ok=false;break;}if(!ok)continue;vector<int>H;for(int x:G)if(trmap[x][t]==t)H.push_back(x);atom.push_back({ty,t});atomdfs(i+1,H);atom.pop_back();if(got)return;}}
'''+s[i:]
s=s.replace('if(ac==5)controltest();','preAtoms();if(ac==5)controltest();').replace('rares(0,rootG);','orderAtoms.clear();for(int ty:{4,3})for(int j=0;j<cnt[ty];j++)orderAtoms.push_back(ty);atomdfs(0,rootG);')
f=(p/'layers.cpp').read_text();f=f[:f.index('bool alldeg()')]+f[f.index('void setup()'):f.index('int main(')];heads='\n'.join('#include <'+w+'>'for w in 'algorithm array cassert cstdint cstdlib fstream iostream iterator map numeric random set string tuple utility vector'.split());f=f.replace('#include <bits/stdc++.h>',heads);s=f+s[s.index('using U64='):];(p/'atoms.cpp').write_text(s)
