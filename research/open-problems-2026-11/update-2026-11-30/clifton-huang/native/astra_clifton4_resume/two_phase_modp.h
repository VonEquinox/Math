#ifndef TWO_PHASE_MODP_H
#define TWO_PHASE_MODP_H
#include "two_phase_low_cover.h"
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <vector>
#include <set>
#include <numeric>
namespace tm3 {
using B=twinlow::B;
struct Sys{
 int a[12][13]={},p=3;
 bool add(int x,int v){
  int r[13];for(int j=0;j<12;j++)r[j]=(x>>j)&1;r[12]=v%p;
  for(int t=0;t<12;t++)if(r[t]){
   if(a[t][t]){int q=r[t];for(int j=t;j<=12;j++)r[j]=(r[j]+p*p-q*a[t][j])%p;}
   else {
    int iv=1;while((iv*r[t])%p!=1)iv++;
    for(int j=t;j<=12;j++)a[t][j]=r[j]*iv%p;
    return true;
   }
  }
  return !r[12];
 }
 std::vector<int> free_columns()const {std::vector<int>v;for(int i=0;i<12;i++)if(!a[i][i])v.push_back(i);return v;}
};
struct Solver{
 int r[4],eligible[1280];std::vector<int>X;
 void init(int P,int Q,int C,int M,const std::vector<int>&Y){
  X=Y;r[0]=C;r[1]=C;r[2]=C^P;r[3]=C^P;
  if(M==4){r[1]=C^P;r[2]=C^Q;r[3]=C^P^Q;}
  for(int i=0;i<(int)X.size();i++){
   eligible[i]=0;int x=X[i];if(!(__builtin_popcount(P&x)&1))continue;
   for(int j=0;j<4;j++)if(!(__builtin_popcount(x&r[j])&1))eligible[i]|=1<<j;
   assert(__builtin_popcount(eligible[i])==2);
  }
 }
 int steps;
 bool possible(const B&T,const B&U,int mod){
  Sys A[4];std::vector<int>rel[4];B req[4][4];
  for(int i=0;i<4;i++){A[i].p=mod;assert(A[i].add(4095,4));}
  for(int i=T._Find_first();i<1280;i=T._Find_next(i)){
   int h=eligible[i];assert(h&&__builtin_popcount(h)==2);
   for(int t=h;t;t&=t-1)if(!A[__builtin_ctz(t)].add(X[i],2))return false;
  }
  if(U.none())return true;
  for(int i=U._Find_first();i<1280;i=U._Find_next(i)){
   int h=eligible[i];assert(h&&__builtin_popcount(h)==2);int a=__builtin_ctz(h),b=__builtin_ctz(h&(h-1));
   req[a][b].set(i);req[b][a].set(i);rel[a].push_back(i);rel[b].push_back(i);
  }
  std::vector<B>V[4];
  for(int j=0;j<4;j++){
   if(rel[j].empty()){V[j].push_back({});continue;}
   auto free=A[j].free_columns();int n=1;for(int i:free)n*=mod;
   if(n>729 || n*(int)rel[j].size()>250000)return true; // unknown branches are retained
   std::set<std::vector<int>> seen;
   int tar=mod==2?0:2;
   for(int z=0;z<n;z++){
    int v[12]={},w=z;for(int i:free){v[i]=w%mod;w/=mod;}
    for(int i=11;i>=0;i--)if(A[j].a[i][i]){
     int r=A[j].a[i][12]+13*mod*mod;for(int k=i+1;k<12;k++)r-=A[j].a[i][k]*v[k];v[i]=r%mod;
    }
    std::vector<int> hit;hit.reserve(rel[j].size());
    for(int i:rel[j]){
     int d=0;for(int x=X[i];x;x&=x-1)d+=v[__builtin_ctz(x)];
     if(d%mod==tar)hit.push_back(i);
    }
    if(hit.size()==rel[j].size()){B b;for(int i:hit)b.set(i);V[j]={b};break;}
    if(seen.insert(hit).second){B b;for(int i:hit)b.set(i);V[j].push_back(b);}
   }
   if(V[j].empty())return false;
  }
  B cap[4];for(int j=0;j<4;j++)for(const auto&b:V[j])cap[j]|=b;
  for(int i=0;i<4;i++)for(int j=0;j<i;j++)if((req[i][j]&~(cap[i]|cap[j])).any())return false;
  int order[]={0,1,2,3};std::sort(order,order+4,[&](int i,int j){return V[i].size()<V[j].size();});
  B chosen[4];steps=0;
  auto dfs=[&](auto&&dfs,int l)->bool{
   if(++steps>4096)return true; // unknown remains possible
   if(l==4)return true;
   int j=order[l];
   for(const B&v:V[j]){
    bool yes=true;for(int k=0;k<4;k++){
     if(k==l)continue;int i=order[k];
     if((req[i][j]&~(v|(k<l?chosen[i]:cap[i]))).any()){yes=false;break;}
    }
    if(!yes)continue;
    chosen[j]=v;if(dfs(dfs,l+1))return true;
   }
   return false;
  };
  return dfs(dfs,0);
 }
};
}
#endif
