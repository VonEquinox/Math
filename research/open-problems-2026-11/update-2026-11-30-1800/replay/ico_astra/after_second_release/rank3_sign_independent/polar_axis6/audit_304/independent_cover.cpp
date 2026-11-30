#include<bits/stdc++.h>
using namespace std;
using U=uint32_t;using W=uint64_t;
struct Placement{U support;int pent;};
vector<vector<Placement>> menu;vector<int> sizes;
vector<pair<int,int>> run;
U PENT;
int free_pent;long long work;
struct Key{int st,left,from,p;U used;
 bool operator==(Key const&k)const{return st==k.st&&left==k.left&&from==k.from&&p==k.p&&used==k.used;}};
struct Hash{size_t operator()(Key const &v)const{return ((W)v.used*0x9e3779b185ebca87ULL)^((W)(v.st+500*v.left+20000*v.from+1600000*v.p)*0xbf58476d1ce4e5b9ULL);}};
unordered_set<Key,Hash> failed;
int dfs(int st,int left,int from,int shortn,U used){
 if(++work>7000000LL)return -1;
 if(st==(int)run.size())return shortn+min(free_pent,__builtin_popcount(PENT&~used))>=4;
 if(!left)return dfs(st+1,st+1<(int)run.size()?run[st+1].second:0,0,shortn,used);
 Key key{st,left,from,shortn,used};if(failed.count(key))return 0;
 const auto &m=menu[run[st].first];
 for(int z=st;z<(int)run.size();z++){
  auto [t,n]=run[z];int needed=(z==st?left:n);
  const auto &a=menu[t];int p=0;U avail=0;
  for(int j=(z==st?from:0);j<(int)a.size();j++)if(!(a[j].support&used)){p++;avail|=a[j].support;}
  if(p<needed||__builtin_popcount(avail)<needed*sizes[t]){failed.insert(key);return 0;}
 }
 for(int j=from;j<(int)m.size();j++){
  auto q=m[j];if(q.support&used)continue;
  int p=dfs(st,left-1,j+1,min(4,shortn+q.pent),used|q.support);
  if(p)return p;
 }
 failed.insert(key);return 0;
}
extern "C" void make(int n,int const* len,U const* masks,int const* hit,U P){
 PENT=P;menu.assign(n,{});sizes.assign(n,0);int pos=0;
 for(int i=0;i<n;i++){
  for(int j=0;j<len[i];j++,pos++){
   menu[i].push_back({masks[pos],hit[pos]});sizes[i]=__builtin_popcount(masks[pos]);
  }
  reverse(menu[i].begin(),menu[i].end());
 }
}
extern "C" int pack(int const*x,int freeP){
 free_pent=freeP;run.clear();work=0;failed.clear();
 for(int i=0;i<(int)menu.size();i++)if(x[i])run.emplace_back(i,x[i]);
 sort(run.begin(),run.end(),[&](auto a,auto b){
  return make_tuple(menu[a.first].size(),-sizes[a.first],-a.first)<make_tuple(menu[b.first].size(),-sizes[b.first],-b.first);
 });
 return dfs(0,run.empty()?0:run.front().second,0,0,0);
}
