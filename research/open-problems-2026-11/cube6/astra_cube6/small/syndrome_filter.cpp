// Integer layer-excess syndrome obstruction. All only-necessary GF(2) tests.
// Never reject on truncated enumeration; heuristics affect runtime only.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U x){return __builtin_popcountll(x);}struct Basis{U b[64]={};void put(U x){while(x){int j=63-__builtin_clzll(x);if(!b[j]){b[j]=x;return;}x^=b[j];}}U rem(U x){for(int j=62;j>=0;j--)if((x>>j&1)&&b[j])x^=b[j];return x;}};
struct C{int g,o;vector<int>t,n;vector<vector<int>>cols;};vector<U>A;U layer[4];int maxSize;int64_t tests=0,miss=0;
bool feasible(const C&c,const vector<int>&d){int E[4]={};U origin=0;
 for(int i=0;i<63;i++)if(d[i]&1)origin^=1ull<<i;
 for(int j=0;j<(int)c.n.size();j++){
  if(c.n[j]&1)origin^=A[c.cols[j][0]];
  for(int l=1;l<=3;l++)E[l]+=c.n[j]*pc(A[c.cols[j][0]]&layer[l]);}
 for(int l=1;l<=3;l++)for(U v=layer[l];v;v&=v-1)E[l]-=d[__builtin_ctzll(v)];
 for(int subset:{1,2,4,3,5,6,7}){U X=0;for(int l=1;l<=3;l++)if(subset>>(l-1)&1)X|=layer[l];
  Basis base;for(const auto&g:c.cols){U z=A[g[0]];for(int h:g)base.put((A[h]^z)&X);}U goal=base.rem(origin&X);int r=0;for(U v=X;v;v&=v-1)r+=!base.b[__builtin_ctzll(v)];if(!r)continue;
  vector<pair<int,vector<U>>> sets;
  for(int l=1;l<=3;l++)if(subset>>(l-1)&1){set<U>v;for(U s=layer[l];s;s&=s-1)v.insert(base.rem(1ull<<__builtin_ctzll(s)));sets.emplace_back(E[l],vector<U>(v.begin(),v.end()));}
  vector<vector<U>>paths;bool skip=false;for(auto &[e,arr]:sets){vector<U>reach={0};
   for(int i=0;i<e;i++){if((long long)reach.size()*arr.size()>4ll*maxSize){skip=true;break;}
    vector<U>v;v.reserve(reach.size()*arr.size());for(U a:reach)for(U b:arr)v.push_back(a^b);sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());reach.swap(v);if(reach.size()>(size_t)maxSize){skip=true;break;}
   }if(skip)break;paths.push_back(move(reach));}
  if(skip){miss++;continue;}sort(paths.begin(),paths.end(),[](auto&a,auto&b){return a.size()<b.size();});
  if(paths.size()==3 && paths[0].size()*paths[1].size()>(size_t)maxSize*10){miss++;continue;}
  tests++;bool found=0;if(paths.size()==1)found=binary_search(paths[0].begin(),paths[0].end(),goal);
  else if(paths.size()==2){for(U s:paths[0])if(binary_search(paths[1].begin(),paths[1].end(),s^goal)){found=1;break;}}
  else for(U s:paths[0]){for(U t:paths[1])if(binary_search(paths[2].begin(),paths[2].end(),s^t^goal)){found=1;break;}if(found)break;}
  if(!found)return false;
 }return true;}
int main(int ac,char**av){string stem=av[1],file=av[2],out=av[3];maxSize=atoi(av[4]);ifstream f(stem+".graphs");vector<vector<int>>D;int g,E,o,n,j;while(f>>j>>g>>E>>o>>n){D.emplace_back(63);for(int&v:D.back())f>>v;}
 {ifstream ff("nonedge.bin",ios::binary);U a;while(ff.read((char*)&a,8))A.push_back(a);}int z=0;for(int x=1;x<128;x++)if(pc(x)<=3)layer[pc(x)]|=1ull<<z++;
 ifstream in(file);ofstream ou(out);int pass=0,ct=0;string ln;while(getline(in,ln)){istringstream is(ln);C c;is>>c.g>>c.o>>n;c.cols.resize(n);for(int i=0;i<n;i++){int t,m,s;is>>t>>m>>s;c.t.push_back(t);c.n.push_back(m);c.cols[i].resize(s);}for(auto&v:c.cols)for(int&j:v)is>>j;
 if(feasible(c,D[c.g])){ou<<ln<<'\n';pass++;}ct++;}
 cout<<"TOTAL "<<ct<<" joint layer-parity admissible "<<pass<<" exact layer tests "<<tests<<" capped/skipped "<<miss<<endl;}
