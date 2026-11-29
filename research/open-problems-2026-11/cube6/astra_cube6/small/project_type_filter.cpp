// Every possible extension after contracting a genuine cut yields a valid 5D
// cover. Thus the NUMBER of columns whose envelope family INTERSECTS S (not
// the number forced into S) is at most the aggregate 5D maximum on types S.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using M=uint32_t;int pc(U a){return __builtin_popcountll(a);}
struct C{int g,o;vector<int>t,m;vector<vector<int>>x;};struct R{int e;M S;int hi;};
int main(int ac,char**av){ifstream ef("typeext5.bin",ios::binary);vector<array<M,21>>ext;array<M,21>z;while(ef.read((char*)z.data(),sizeof(z)))ext.push_back(z);assert(ext.size()==223538);
 vector<int>G;{ifstream f("six7.graphs");int g,m,e,o,n;while(f>>g>>m>>e>>o>>n){G.push_back(m);for(int j=0;j<63;j++){int d;f>>d;}}}
 map<int,vector<pair<M,int>>>cr;{ifstream f("local5bounds7.txt");int e,n,b;M s;while(f>>e>>n)for(int i=0;i<n;i++){f>>s>>b;cr[e].push_back({s,b});}}
 ifstream f(av[1]);ofstream out(av[2]),rows(av[3]);int keep=atoi(av[4]);long long n0=0,nok=0,s0=0,s1=0,rn=0;int g,o,n;
 while(f>>g>>o>>n){C c{g,o};for(int j=0;j<n;j++){int t,m,h;f>>t>>m>>h;c.t.push_back(t);c.m.push_back(m);c.x.emplace_back(h);s0+=h;}
  for(auto&v:c.x)for(int&z:v)f>>z;int graph=G[g],E=pc(graph),h=18-E;n0++;bool good=true;
  vector<R>rr;for(int m=graph;m;m&=m-1){int e=__builtin_ctz(m);for(auto[s,b]:cr[E])rr.push_back({e,s,b});}
  // The nonunit-projection price and other few-slot restrictions are particularly cheap.
  sort(rr.begin(),rr.end(),[](auto a,auto b){return a.hi<b.hi;});
  map<vector<int>,int> add;
  for(int it=0;good&&it<5;it++){
   bool change=false;add.clear();for(auto[e,S,up]:rr){vector<int>cnt;int lo=0,hi=0;
    for(int k=0;k<n;k++){int z=0;for(int j:c.x[k])z+=bool(ext[j][e]&S);cnt.push_back(z);if(z)hi+=c.m[k];if(z==c.x[k].size())lo+=c.m[k];}
    if(lo>up){good=false;break;}if(hi<=up)continue;
    if(lo==up){for(int k=0;k<n;k++)if(cnt[k]&&cnt[k]<c.x[k].size()){auto&v=c.x[k];v.erase(remove_if(v.begin(),v.end(),[&](int j){return bool(ext[j][e]&S);}),v.end());assert(v.size());change=true;}continue;}
    vector<int>ids;for(auto&v:c.x)for(int j:v)if(ext[j][e]&S)ids.push_back(j);sort(ids.begin(),ids.end());auto [q,newkey]=add.emplace(move(ids),up);if(!newkey)q->second=min(q->second,up);
   }if(!change)break;
  }
  if(!good)continue;nok++;out<<g<<" "<<o<<" "<<n;for(int k=0;k<n;k++)out<<" "<<c.t[k]<<" "<<c.m[k]<<" "<<c.x[k].size();for(auto&v:c.x)for(int j:v)out<<" "<<j,s1++;out<<endl;
  vector<pair<int,vector<int>>>as;for(auto &q:add)as.emplace_back(q.second,q.first);sort(as.begin(),as.end(),[](auto&a,auto&b){return a.first!=b.first?a.first<b.first:a.second.size()>b.second.size();});
  if(as.size()>keep)as.resize(keep);rows<<g<<" "<<o<<" "<<as.size()<<endl;for(auto&[u,js]:as){rows<<((1u<<(u+1))-1u)<<" "<<js.size();for(int j:js)rows<<" "<<j;rows<<endl;}rn+=as.size();
 }
 cout<<"TOTAL "<<n0<<" profiles "<<nok<<" survive all compatible 5-D type capacities; candidate entries "<<s0<<" to "<<s1<<"; additional upper rows "<<rn<<endl;return 0;}
