#ifndef P0_ACTUAL_JOINT_CAP_H
#define P0_ACTUAL_JOINT_CAP_H
#include "two_phase_real_lows_price.h"
#include <algorithm>
#include <vector>
#include <array>
#include <bitset>
namespace p0joint {
using U=twinlow::U;
const U rhs=twinlow::rhs;
struct C3{int n;std::array<U,3> v;};
struct P0{
 int P,Q,C,M; int steps;
 std::vector<int> X;
 std::vector<int> H; int h1=0;
 void init(int p,int q,int c,int m,const std::vector<int>&x){P=p;Q=q;C=c;M=m;X=x;}
 void good(const std::array<int,7>&a,const std::array<int,7>&b,const std::array<int,7>&v){
  h1=0;for(int j=0;j<7;j++)h1^=a[j]|(v[j]==1?b[j]:0);
  H.assign(X.size(),0);
  for(int i=0;i<(int)X.size();i++)for(int j=0;j<7;j++)if(__builtin_popcount(a[j]&X[i])-v[j]*__builtin_popcount(b[j]&X[i])==1)H[i]++;
 }
 bool dfs(twinlow::Gf t,const std::vector<C3>&all){
  if(++steps>240)return true;
  U pick=0;int k=4;bool gain;
  do{gain=false;pick=0;k=4;
   for(const auto&c:all){
    U u[3]={};int n=0;bool ok=false;
    for(int j=0;j<c.n;j++){
     U x=t.reduce(c.v[j]);if(x==0){ok=true;break;}if(x==rhs)continue;
     bool dup=false;
     for(int i=0;i<n;i++){if((u[i]^x)==rhs){ok=true;break;}if(u[i]==x)dup=true;}
     if(ok)break;if(!dup)u[n++]=x;
    }
    if(ok)continue;
    if(n==0)return false;
    if(n==1){if(!t.add(u[0]))return false;gain=true;}
    else if(n<k){k=n;pick=u[0];}
   }
  }while(gain);
  if(!pick)return true;
  twinlow::Gf u=t;return (u.add(pick)&&dfs(u,all))||(t.add(pick^rhs)&&dfs(t,all));
 }
 bool pass(int S,const actual_low::True*const*V){
  twinlow::Gf F;
  if(!F.add(4095|((__builtin_popcount(P)/2%2)*rhs))||
     !F.add((U(4095)<<12)|((__builtin_popcount(Q)/2%2)*rhs))||
     !F.add((U(4095)<<24)|((__builtin_popcount(P)/2%2)*rhs)))return false;
  std::vector<C3> all;
  for(int i=0;i<(int)X.size();i++){
   int x=X[i];int low=0;for(int j=0;j<4;j++)low+=V[j]->hit0[i];int need=4-H[i]-low;
   if(need<=0)continue;
   int q=__builtin_popcount(Q&x)&1, l=__builtin_popcount((h1^S)&x)&1;
   if(M==4)l^=q; // four half-raw representatives add to 2Q (mod 4), for P⊂Q.
   if(need>5-2*q)return false;
   U px=U(x)|((__builtin_popcount(x&P)/2%2)*rhs);
   U qx=(U(x)<<12)|((__builtin_popcount(x&Q)/2%2)*rhs);
   U ax=(U(x)<<24)|((1^(__builtin_popcount(x&P)/2%2))*rhs);
   U rows[]={px,qx,ax};
   int keys=q?5:7,seen=0;
   for(int s=0;s<8;s++)if((s&keys)==s){
    int a=s>>2&1,par=l^a;
    int cap=a+(2-par)*(__builtin_popcount(s&3));
    if(cap>=need)seen|=1<<s;
   }
   if(!seen)return false;
   for(int j=0;j<3;j++)if(keys>>j&1){
    bool z=false,c=false;
    for(int k=0;k<8;k++)if(seen>>k&1){if(k>>j&1)c=true;else z=true;}
    if(!z&&!F.add(rows[j]))return false;
    if(!c&&!F.add(rows[j]^rhs))return false;
   }
   for(int s=0;s<8;s++)if((s&keys)==s&&(seen>>s&1)==0){
    C3 c{};for(int j=0;j<3;j++)if(keys>>j&1)c.v[c.n++]=rows[j]^((s>>j&1)*rhs);
    all.push_back(c);
   }
  }
  steps=0;return dfs(F,all);
 }
};
}
#endif
