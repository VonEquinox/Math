// Exact real two-hyperplane multicover oracle on seven Boolean coordinates. A set S lies on a nonorigin hyperplane iff [A|1] and A have equal rank. Since every <=8 order minor of our 0/1 augmented rows has abs <=8^4=4096, reduction modulo 8191 preserves all relevant ranks. We may assign each one-needed point to either color, while all two-needed points are assigned jointly to both.
#pragma once
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
namespace Native2{
using T=uint64_t;using B=std::array<T,2>;static constexpr int p=8191;static int inv[p];
struct Sys{std::array<std::array<int16_t,8>,7> a{};int rank=0;};
inline int ad(Sys const&s,int pt,Sys*out=nullptr){
 std::array<int,8>v{};for(int i=0;i<7;i++)v[i]=(pt>>i)&1;v[7]=1;
 for(int i=0;i<7;i++)if(v[i]){
  if(!s.a[i][i]){
   if(out){*out=s;out->rank++;int k=inv[v[i]];for(int j=i;j<8;j++)out->a[i][j]=(v[j]*k)%p;}return 1;
  }
  int k=v[i];for(int j=i+1;j<8;j++){int z=(v[j]-k*s.a[i][j])%p;v[j]=z<0?z+p:z;}
 }
 return v[7]?-1:0;
}
inline bool ge(B x,B y){return !(x[0]&~y[0])&&!(x[1]&~y[1]);}inline void set(B&s,int j){s[j>>6]|=T(1)<<(j&63);} inline void del(B&s,int j){s[j>>6]&=~(T(1)<<(j&63));}
struct Exp{Sys q;B hit{},bad{};};inline Exp full(Sys const&q){Exp a;a.q=q;for(int s=1;s<128;s++){int v=ad(q,s);if(!v)set(a.hit,s);if(v<0)set(a.bad,s);}return a;}
inline bool branch(Exp const&A,Exp const&C,B q,bool eq=false){
 for(int i=0;i<2;i++){q[i]&=~(A.hit[i]|C.hit[i]);if(q[i]&A.bad[i]&C.bad[i])return 0;}if(!(q[0]|q[1]))return 1;
 B xa,xc;for(int i=0;i<2;i++){xa[i]=q[i]&C.bad[i];xc[i]=q[i]&A.bad[i];}if(xa[0]|xa[1]|xc[0]|xc[1]){
  Sys u=A.q,v=C.q;for(int side=0;side<2;side++){auto &s=side?xc:xa;auto &sys=side?v:u;for(int j=0;j<2;j++)for(T b=s[j];b;b&=b-1){int z=64*j+__builtin_ctzll(b);Sys k;int t=ad(sys,z,&k);if(t<0)return false;if(t>0)sys=k;del(q,z);}}
  return branch(full(u),full(v),q);
 }
 int side=q[0]?0:1,z=64*side+__builtin_ctzll(q[side]);del(q,z);Sys t;int flag=ad(A.q,z,&t);assert(flag==1);if(branch(full(t),C,q))return true;if(eq)return false;flag=ad(C.q,z,&t);assert(flag==1);return branch(A,full(t),q);
}
inline void init(){if(inv[1])return;inv[1]=1;for(int a=2;a<p;a++)inv[a]=p-(long long)(p/a)*inv[p%a]%p;}
inline bool allow(std::array<signed char,128>const&slack,bool fast=false){
 init();Sys b;B ones{};int must=0,any=0;for(int i=0;i<127;i++){if(slack[i]<0)return false;if(slack[i]==0){Sys d;int v=ad(b,i+1,&d);if(v<0)return false;if(v>0)b=d;must++;}else if(slack[i]==1){set(ones,i+1);any++;}}
 if(!any)return true;if(fast){/* Safe prefix relaxation: never use expensive two-color search on weak small sets. */if(must<3||any<4)return true;
  if(b.rank<5)return true;
 }
 Exp u=full(b);return branch(u,u,ones,true);
}
}
