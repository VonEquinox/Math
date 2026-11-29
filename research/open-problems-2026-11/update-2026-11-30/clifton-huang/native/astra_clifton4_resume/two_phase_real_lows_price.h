#ifndef TWO_PHASE_REAL_LOWS_PRICE_H
#define TWO_PHASE_REAL_LOWS_PRICE_H
#include "two_phase_low_cover.h"
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <fstream>
#include <string>
#include <vector>
namespace actual_low {
using B=twinlow::B;
struct True{B hit;std::bitset<1024> hit0;int s;std::array<int,3> w;};
struct Solver{
 int r[4],P,Q,C,M,eq[1280],sy[8],plen;
 std::vector<int> X,X0;
 std::vector<True>V[4];
 B mask[4];
 std::string bank;
 std::array<int,3> other{};
 static constexpr int Wt[3]={0,10000,30000};
 std::array<int,3> bankcap(const std::string&f,int want){
  std::array<int,3> z{};std::ifstream r(f);
  for(int w,d;r>>w>>d;){int a=0,h=0;for(int j=0;j<12;j++){int x;r>>x;a+=(x&1);h+=x==d;}if(want>=0&&a!=want)continue;
    for(int j=0;j<3;j++)z[j]=std::max(z[j],w+Wt[j]*h);
  }
  for(int i:z)assert(i>0);return z;
 }
 bool made=false;
 void init(int p,int q,int c,int m,const std::vector<int>&x,const std::string&fn){
  P=p;Q=q;C=c;M=m;X=x;bank=fn;
  std::string z=bank.substr(0,bank.find_last_of('/')+1);
  auto a=bankcap(bank,4),b=bankcap(z+"h4",4),h=bankcap(z+"h6",6);
  for(int j=0;j<3;j++)other[j]=a[j]+2*b[j]+2*h[j];
  for(int i=1;i<2048;i++)if(!(__builtin_popcount(i&P)&1))X0.push_back(i);
  r[0]=C;r[1]=C;r[2]=C^P;r[3]=C^P;
  if(M==4){r[1]=C^P;r[2]=C^Q;r[3]=C^P^Q;}
  plen=m==1?4:8;
  for(int s=0;s<plen;s++)sy[s]=(s&1?P:0)^(s&2?C:0)^(s&4?Q:0);
  for(int i=0;i<(int)X.size();i++){
   eq[i]=0;if(!(__builtin_popcount(P&X[i])&1))continue;
   for(int j=0;j<4;j++)if(!(__builtin_popcount(r[j]&X[i])&1)){mask[j].set(i);eq[i]|=1<<j;}
   assert(__builtin_popcount(eq[i])==2);
  }
 }
 void build(){
  if(made)return;made=true;
  std::vector<std::pair<int,std::array<int,12>>>bank_;
  std::ifstream f(bank);
  int w,d;std::array<int,12> v;
  while(f>>w>>d){int t=0;for(int&x:v){f>>x;t+=x;}assert(d==2&&t==4);bank_.push_back({w,v});}
  assert(bank_.size()==162);
  for(int q=0;q<4;q++){
   int u=r[q];std::vector<int> i1,i0;
   for(int i=0;i<12;i++)((u>>i&1)?i1:i0).push_back(i);
   for(const auto& [w,raw]:bank_){
    std::vector<int>a,b;int ns=0;for(int x:raw){((x&1)?a:b).push_back(x);ns+=(x==2);}
    if(a.size()!=i1.size())continue;
    assert(b.size()==i0.size());std::sort(a.begin(),a.end());std::sort(b.begin(),b.end());
    do{
     do{
      int x[12];for(int i=0;i<(int)a.size();i++)x[i1[i]]=a[i];for(int i=0;i<(int)b.size();i++)x[i0[i]]=b[i];
      int sb=0;for(int i=0;i<12;i++)sb|=(((x[i]-(u>>i&1))/2)&1)<<i;
      int s[2048]={};for(int i=1;i<2048;i++)s[i]=s[i&(i-1)]+x[__builtin_ctz(i)];
      True y{};y.s=sb;for(int j=0;j<3;j++)y.w[j]=w+ns*Wt[j];
      for(int t=mask[q]._Find_first();t<1280;t=mask[q]._Find_next(t))if(s[X[t]]==2)y.hit.set(t);
      for(int i=0;i<(int)X0.size();i++)if(s[X0[i]]==2)y.hit0.set(i);
      V[q].push_back(y);
     }while(std::next_permutation(b.begin(),b.end()));
    }while(std::next_permutation(a.begin(),a.end()));
   }
   assert(!V[q].empty());
  }
 }
 template<class F> bool pass(const B&T,const B&U,int Smask,int gw,int gn,F final){
  build();
  B req[4][4],cap[4];for(int i=U._Find_first();i<1280;i=U._Find_next(i)){
   int h=eq[i];assert(__builtin_popcount(h)==2);
   int a=__builtin_ctz(h),b=__builtin_ctz(h&(h-1));req[a][b].set(i);req[b][a].set(i);
  }
  std::array<int,3> reqw{};
  for(int j=0;j<3;j++)reqw[j]=2810576-gw+Wt[j]*(48-gn)-other[j];
  std::array<int,3> capw[4]{};
  std::vector<const True*>choices[4];
  for(int i=0;i<4;i++){
   B r=mask[i]&T;
   for(const auto&v:V[i])if((r&~v.hit).none()){choices[i].push_back(&v);cap[i]|=v.hit;for(int j=0;j<3;j++)capw[i][j]=std::max(capw[i][j],v.w[j]);}
   if(choices[i].empty())return false;
  }
  for(int i=0;i<4;i++)for(int j=0;j<i;j++)if((req[i][j]&~(cap[i]|cap[j])).any())return false;
  int perm[]={0,1,2,3};std::sort(perm,perm+4,[&](int a,int b){return choices[a].size()<choices[b].size();});
  std::vector<const True*>last[4096];for(auto x:choices[perm[3]])last[x->s].push_back(x);
  std::array<int,3> future[5]{};
  for(int i=3;i>=0;i--)for(int j=0;j<3;j++)future[i][j]=future[i+1][j]+capw[perm[i]][j];
  const True*selected[4]={};int budget=0;
  auto dfs=[&](auto&&dfs,int i,int sg,std::array<int,3> m)->bool{
   for(int j=0;j<3;j++)if(m[j]+future[i][j]<reqw[j])return false;
   if(budget>250000)return true;
   int j=perm[i];
   auto can=[&](const True* a)->bool{
    for(int q=0;q<3;q++)if(m[q]+a->w[q]+future[i+1][q]<reqw[q])return false;
    for(int k=0;k<4;k++)if(k!=i&&(req[j][perm[k]]&~(a->hit|(k<i?selected[perm[k]]->hit:cap[perm[k]]))).any())return false;
    return true;
   };
   if(i==3){
    for(int b=0;b<plen;b++)if(Smask>>b&1)for(auto v:last[sg^sy[b]]){
     if(++budget>250000)return true;
     if(!can(v))continue;selected[j]=v;
     if(final(sy[b],selected))return true;
    }
    return false;
   }
   for(auto v:choices[j]){
    if(++budget>250000)return true;
    if(!can(v))continue;
    selected[j]=v;auto c=m;for(int q=0;q<3;q++)c[q]+=v->w[q];if(dfs(dfs,i+1,sg^v->s,c))return true;
   }
   return false;
  };
  return dfs(dfs,0,0,{});
 }
};
}
#endif
