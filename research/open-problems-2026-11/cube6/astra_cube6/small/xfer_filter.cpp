#include <bits/stdc++.h>
using namespace std;using A=array<int,4>;struct Ca{int g,o;vector<int>type,n;vector<vector<int>>c;};vector<array<uint16_t,21>>mask;vector<vector<A>>rr;
bool pred(int id, int e,int S,bool lower){int b=mask[id][e];if(!lower)return b&S;return !(b&0x8000)&&((b&0x7fff&~S)==0);}
bool pref(Ca&c,map<vector<int>,pair<int,int>>&out){int h=accumulate(c.n.begin(),c.n.end(),0);
 for(int it=0;it<10;it++){bool ch=0;out.clear();for(auto [e,S,lo,hi]:rr[c.g])for(bool lower:{true,false}){
  if((lower&&lo<=0)||(!lower&&hi>=h))continue;int mi=0,ma=0;vector<int>ns;for(int k=0;k<(int)c.n.size();k++){int cnt=0;for(int j:c.c[k])cnt+=pred(j,e,S,lower);ns.push_back(cnt);if(cnt)ma+=c.n[k];if(cnt==(int)c.c[k].size())mi+=c.n[k];}
  if((lower&&lo>ma)||(!lower&&hi<mi))return false;
  if((lower&&lo<=mi)||(!lower&&hi>=ma))continue;
  if((lower&&lo==ma)||(!lower&&hi==mi)){for(int k=0;k<(int)c.n.size();k++)if(ns[k]&&ns[k]<(int)c.c[k].size()){
    auto&x=c.c[k];x.erase(remove_if(x.begin(),x.end(),[&](int j){return pred(j,e,S,lower)!=lower;}),x.end());assert(!x.empty());ch=1;}continue;}
  vector<int>sig;for(auto&g:c.c)for(int j:g)if(pred(j,e,S,lower))sig.push_back(j);sort(sig.begin(),sig.end());
  auto [t,added]=out.emplace(move(sig),make_pair(0,h));auto&pr=t->second;if(lower)pr.first=max(pr.first,lo);else pr.second=min(pr.second,hi);if(pr.first>pr.second)return false;
 }if(!ch)break;}
 return true;}
int main(int ac,char**av){ifstream tr(av[1]),inp(av[2]),mf("cutext5.bin",ios::binary);ofstream out(av[3]),ex(av[4]);int limit=atoi(av[5]);array<uint16_t,21>m;while(mf.read((char*)&m,sizeof(m)))mask.push_back(m);assert(mask.size()==223538);
 int g,n,o;while(tr>>g>>n){vector<A>r(n);for(auto&q:r)for(int&v:q)tr>>v;rr.push_back(move(r));}
 int tested=0,passed=0;long long cells=0;while(inp>>g>>o>>n){Ca c;c.g=g;c.o=o;c.c.resize(n);for(int i=0;i<n;i++){int t,m,z;inp>>t>>m>>z;c.type.push_back(t);c.n.push_back(m);c.c[i].resize(z);}for(auto&u:c.c)for(int&j:u)inp>>j;tested++;
 map<vector<int>,pair<int,int>>R;if(!pref(c,R))continue;out<<g<<' '<<o<<' '<<n;for(int i=0;i<n;i++)out<<' '<<c.type[i]<<' '<<c.n[i]<<' '<<c.c[i].size();for(auto&v:c.c)for(int j:v)out<<' '<<j,cells++;out<<'\n';passed++;
 vector<tuple<int,vector<int>,unsigned>>sc;int h=accumulate(c.n.begin(),c.n.end(),0);for(auto &[s,p]:R){auto [l,u]=p;unsigned al=((1u<<(u+1))-1)^((1u<<l)-1u);sc.emplace_back(u-l,s,al);}
 sort(sc.begin(),sc.end());if(sc.size()>(size_t)limit)sc.resize(limit);ex<<g<<' '<<o<<' '<<sc.size()<<"\n";for(auto&[_,a,w]:sc){ex<<w<<' '<<a.size();for(int j:a)ex<<' '<<j;ex<<"\n";}
 }cout<<"TOTAL "<<tested<<" contraction-admissible "<<passed<<" residual columns "<<cells<<endl;}
