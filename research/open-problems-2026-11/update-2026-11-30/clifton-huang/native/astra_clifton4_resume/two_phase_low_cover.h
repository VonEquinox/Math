#ifndef TWO_PHASE_LOW_COVER_H
#define TWO_PHASE_LOW_COVER_H
#include <array>
#include <bitset>
#include <cassert>
#include <vector>
#include <cstdint>
namespace twinlow {
using U=uint64_t;
static constexpr U rhs=U(1)<<48, vars=rhs-1;
struct Gf{
 std::array<U,48>a{};
 bool add(U x){
  while(U u=(x&vars)){
   int j=__builtin_ctzll(u);
   if(a[j])x^=a[j];else{a[j]=x;return true;}
  }
  return !(x&rhs);
 }
 U reduce(U x)const{U u=x&vars;while(u){
  int j=__builtin_ctzll(u);if(a[j]){x^=a[j];u=(x&vars)&(~U(0)<<(j+1));}else u&=u-1;
 }return x;}
};
using B=std::bitset<1280>;
struct Clause{U a,b;};
struct Solver{
 int P,Q,C,mode,plen,Svars[8]; U eq[1280][2]{};
 void init(int p,int q,int c,int m,const std::vector<int>&X){
  P=p;Q=q;C=c;mode=m;
  int r[4]={C,C,C^P,C^P};
  if(m==4){r[1]=C^P;r[2]=C^Q;r[3]=C^P^Q;}
  plen=m==1?4:8;
  for(int s=0;s<plen;s++)Svars[s]=(s&1?P:0)^(s&2?C:0)^(s&4?Q:0);
  for(int i=0;i<(int)X.size();i++){
   int x=X[i];if(!(__builtin_popcount(x&P)&1))continue;
   int t=0;
   for(int j=0;j<4;j++){int n=__builtin_popcount(x&r[j]);if(n%2==0){
    assert(t<2);eq[i][t++]=(U(x)<<(12*j))|(rhs*(1^(n/2%2)));
   }}assert(t==2);
  }
 }
 // A capped relaxed answer is MAYBE, never a negative decision.
 int nodes;
 bool dpll(Gf s,const std::vector<Clause>&cl){
  if(++nodes>96)return true;
  bool gain;Clause branch{};int key=-1;
  do{
   gain=false;key=-1;
   for(auto c:cl){
    U a=s.reduce(c.a),b=s.reduce(c.b);
    if(a==0||b==0)continue;
    if(a==rhs){if(!s.add(b))return false;gain=true;}
    else if(b==rhs){if(!s.add(a))return false;gain=true;}
    else if(a==b){if(!s.add(a))return false;gain=true;}
    else if((a^b)==rhs)continue;
    else {int k=__builtin_popcountll((a|b)&vars);if(key<0||k<key){branch={a,b};key=k;}}
   }
  }while(gain);
  if(key<0)return true;
  Gf u=s;if(u.add(branch.a)&&dpll(u,cl))return true;
  return s.add(branch.a^rhs)&&s.add(branch.b)&&dpll(s,cl);
 }
 bool possible(const B&t,const B&u,int Smask=-1){
  Gf s;
  if(t.none()&&u.none())return true;
  for(int j=0;j<4;j++)if(!s.add((U(4095)<<(12*j)) | ((__builtin_popcount((mode==1?(j<2?C:C^P):(C^(j&1?P:0)^(j&2?Q:0))))>>1&1)*rhs)))return false;
  for(int i=t._Find_first();i<1280;i=t._Find_next(i)){assert(eq[i][0]&&eq[i][1]);if(!s.add(eq[i][0])||!s.add(eq[i][1])) return false;}
  std::vector<Clause> cl;cl.reserve(u.count());
  for(int i=u._Find_first();i<1280;i=u._Find_next(i)){
   U a=s.reduce(eq[i][0]),b=s.reduce(eq[i][1]);
   if(a==rhs&&b==rhs)return false;if(a==0||b==0||(a^b)==rhs)continue;
   cl.push_back({a,b});
  }
  for(int k=0;k<plen;k++){
   if(!(Smask>>k&1))continue;
   Gf v=s;bool good=true;for(int j=0;j<12;j++){U a=(U(1)<<j)|(U(1)<<(12+j))|(U(1)<<(24+j))|(U(1)<<(36+j));if(!v.add(a|(rhs*(Svars[k]>>j&1)))){good=false;break;}}
   if(good){nodes=0;if(dpll(v,cl))return true;}
  }
  return false;
 }
};
}
#endif
