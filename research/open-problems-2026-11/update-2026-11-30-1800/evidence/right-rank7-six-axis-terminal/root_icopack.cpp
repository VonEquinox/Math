#include<bits/stdc++.h>
using namespace std; using U=uint32_t; using W=uint64_t;
struct P{U m;int q;}; vector<vector<P>> T; vector<int> cnt,sz;vector<W> at; U pent;int freep;long long nodes,limit=1200000;
struct K{W code;U m;bool operator==(K const&x)const{return code==x.code&&m==x.m;}};
struct H{size_t operator()(K const&x)const {W z=x.code*0x9e3779b97f4a7c15ULL+ (W)x.m*0xbf58476d1ce4e5b9ULL; z^=z>>31;return z;}};
unordered_set<K,H>M;
int go(U used,int p,W code){
 if(++nodes>limit)return -1;
 if(p+min(freep,__builtin_popcount(pent&~used))<4&&code==0)return 0;
 if(!code)return 1;
 K key{(code<<3)|(W)p,used};if(M.count(key))return 0;
 int k=-1,value=INT_MAX, high=p+min(freep,__builtin_popcount(pent&~used));
 for(int i=0;i<(int)cnt.size();i++)if(cnt[i]){
  int n=0,mt=0;U q=0;
  for(auto x:T[i])if(!(x.m&used)){++n;q|=x.m;mt=max(mt,x.q);}
  if(n<cnt[i]||__builtin_popcount(q)<cnt[i]*sz[i]){M.insert(key);return 0;}
  high+=cnt[i]*mt;
  int w=(n-cnt[i])*32-sz[i];if(w<value){value=w;k=i;}
 }
 if(high<4){M.insert(key);return 0;}
 assert(k>=0);cnt[k]--;
 for(auto x:T[k])if(!(x.m&used)){
  int q=go(used|x.m,min(p+x.q,4),code-at[k]);
  if(q){cnt[k]++;return q;}
 }
 cnt[k]++;M.insert(key);return 0;
}
extern "C" void make(int n,int const* len,U const* masks,int const* hit,U PENT){
 pent=PENT;T.assign(n,{});sz.assign(n,0);int pos=0;
 for(int i=0;i<n;i++)for(int j=0;j<len[i];j++){T[i].push_back({masks[pos],hit[pos]});sz[i]=__builtin_popcount(masks[pos]);pos++;}
}
extern "C" int pack(int const* x,int freeP){
 int n=T.size();freep=freeP;cnt.assign(x,x+n);at.resize(n);
 W p=1,z=0;for(int i=0;i<n;i++){at[i]=p;z+=p*cnt[i];p*=cnt[i]+1;}
 nodes=0;M.clear();return go(0,0,z);
}

