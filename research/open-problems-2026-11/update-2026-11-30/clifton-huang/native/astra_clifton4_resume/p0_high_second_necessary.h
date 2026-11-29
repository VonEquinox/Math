#ifndef P0_HIGH_SECOND_NECESSARY_H
#define P0_HIGH_SECOND_NECESSARY_H
#include "two_phase_low_cover.h"
#include <vector>
#include <array>
namespace pxlo {
using U=twinlow::U;
const U rhs=twinlow::rhs;
struct Pt{int x,k;U p,q,a;};
struct Solver{
 std::vector<Pt> pts;
 int P,Q,C,M;twinlow::Solver box;
 void init(int p,int q,int c,int m){
  P=p;Q=q;C=c;M=m;
  for(int x=1;x<2048;x++){
   if(__builtin_popcount(x&P)&1)continue;
   int Q1=__builtin_popcount(x&Q)&1,C1=__builtin_popcount(x&C)&1;
   int t=0;if(!Q1&&C1)t=1;else if(Q1&&C1&&M==1)t=2;else if(Q1&&M==4)t=3;
   if(!t)continue;
   U f=(__builtin_popcount(x&P)/2%2)*rhs;
   U g=(__builtin_popcount(x&Q)/2%2)*rhs;
   pts.push_back({x,t,U(x)|f,(U(x)<<12)|g,(U(x)<<24)|(f^rhs)});
  }
 }
 bool pass(const std::array<int,7>&po,const std::array<int,7>&ne,const std::array<int,7>&a,int S=-1){
  twinlow::Gf eq;
  if(!eq.add(4095|((__builtin_popcount(P)/2%2)*rhs))||
  !eq.add((U(4095)<<12)|((__builtin_popcount(Q)/2%2)*rhs))||
  !eq.add((U(4095)<<24)|((__builtin_popcount(P)/2%2)*rhs)))return false;
  std::vector<twinlow::Clause> cl;
  int hx=0;for(int j=0;j<7;j++)hx^=(po[j]|(a[j]==1?ne[j]:0));
  for(const Pt&t:pts){
   int h=0;for(int j=0;j<7;j++)if(__builtin_popcount(t.x&po[j])-a[j]*__builtin_popcount(t.x&ne[j])==1)h++;
   int l=S<0?0:__builtin_popcount(t.x&(hx^S))&1;
   if(t.k==1){
     if(h==0){if(!eq.add(t.p)||!eq.add(t.q))return false;if(S>=0&&!eq.add(t.a^(l?0:rhs)))return false;}
     if(h==1){cl.push_back({t.p,t.q});cl.push_back({t.p,t.a});cl.push_back({t.q,t.a});if(S>=0&&l&&!eq.add(t.a))return false;}
     if(h==2)cl.push_back({t.p,t.q});
   }
   if(t.k==2){
    if(h<=0)return false;
    if(h==1){if((S>=0&&!l)||!eq.add(t.p)||!eq.add(t.a))return false;}
    if(h==2&&(!eq.add(t.p)||(S>=0&&l&&!eq.add(t.a))))return false;
    if(h==3)cl.push_back({t.p,t.a});
   }
   if(t.k==3){
    if(h==0&&!eq.add(t.p))return false;
    if(h==1)cl.push_back({t.p,t.a});
   }
  }
  box.nodes=0;return box.dpll(eq,cl);
 }
};
}
#endif
