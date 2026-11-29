// Quotient positive-circuit support catalogues only when an explicitly constructed permutation maps every mask. Pair degrees are only a search order, never the final equivalence.
#include <vector>
#include <array>
#include <string>
#include <cstdint>
#include <cassert>
#include <fstream>
#include <algorithm>
#include <iostream>
#include <map>
#include <set>
using namespace std; int pc(int a){return __builtin_popcount((unsigned)a);}struct T{vector<int>v;array<array<int,10>,10>a{};array<vector<int>,10>p;vector<int>key;T(vector<int>w):v(w){
 sort(v.begin(),v.end());for(int i=0;i<10;i++)for(int j=0;j<10;j++){int m=(1<<i)|(1<<j);for(int u:v)if((u&m)==m)a[i][j]+=pc(u)==3?64:1;}
 vector<vector<int>>K;for(int i=0;i<10;i++){auto&x=p[i];x.push_back(a[i][i]);vector<int>b;for(int j=0;j<10;j++)b.push_back((a[i][j]<<12)|a[j][j]);sort(b.begin(),b.end());x.insert(x.end(),b.begin(),b.end());K.push_back(x);}sort(K.begin(),K.end());for(auto&x:K)key.insert(key.end(),x.begin(),x.end());}};
bool equiv(T&a,T&b){int z[10]={},o[10];vector<int>op[10];for(int i=0;i<10;i++){o[i]=i;for(int j=0;j<10;j++)if(a.p[i]==b.p[j])op[i].push_back(j);}sort(o,o+10,[&](int i,int j){return op[i].size()<op[j].size();});auto rec=[&](auto&&r,int d,int m)->bool{if(d==10){vector<int>v;for(int u:a.v){int e=0;for(int i=0;i<10;i++)if((u>>i)&1)e|=1<<z[i];v.push_back(e);}sort(v.begin(),v.end());return v==b.v;}int u=o[d];for(int j:op[u])if(!(m>>j&1)){bool ok=1;for(int t=0;t<d;t++)if(a.a[u][o[t]]!=b.a[j][z[o[t]]]){ok=0;break;}if(ok){z[u]=j;if(r(r,d+1,m|(1<<j)))return 1;}}return 0;};return rec(rec,0,0);}
int main(int ac,char**av){assert(ac>=3);map<vector<int>,vector<int>>bucket;vector<T>u;vector<pair<int,int>>source;map<pair<int,int>,int>A;set<vector<int>>seen;ofstream out(av[1]);for(int f=2;f<ac;f++){ifstream p(av[f]);assert(bool(p));int x,y,h,n;while(p>>x>>y>>h>>n){vector<int>C(n);for(int&i:C)p>>i;assert(p);sort(C.begin(),C.end());if(!seen.insert(C).second)continue;A[{h,n}]++;T t(C);auto&b=bucket[t.key];bool has=0;for(int j:b)if(equiv(t,u[j])){has=1;break;}if(has)continue;int k=u.size();b.push_back(k);u.push_back(move(t));source.emplace_back(h,n);out<<k<<" 0 0 0 x "<<n<<" "<<h;for(int m:C)out<<" "<<m;out<<"\n";}cout<<"input "<<f-1<<" total source types "<<u.size()<<endl;}
 map<pair<int,int>,int>r;for(auto t:source)r[t]++;for(auto[t,c]:r)cout<<"PASS exact relabeling H/N "<<t.first<<"/"<<t.second<<" literal distinct "<<A[t]<<" classes "<<c<<endl;}
