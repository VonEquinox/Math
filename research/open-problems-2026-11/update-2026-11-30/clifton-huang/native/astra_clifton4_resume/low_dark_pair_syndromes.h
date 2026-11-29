#ifndef LOW_DARK_PAIR_SYNDROMES_H
#define LOW_DARK_PAIR_SYNDROMES_H
#include <array>
#include <vector>
#include <bitset>
#include <cassert>
#include <cstdio>
#ifndef C_MASK
#define C_MASK 0x82c
#endif
namespace ldark {
using B=std::bitset<256>;const int P=15,Q=63,C=C_MASK;
int pc(int x){return __builtin_popcount((unsigned)x);}
int vid[2][256];std::vector<int> X[2];std::vector<int> y[2];
void init(){
 for(int x=1;x<2048;x++)if((pc(x&P)&1)&&(pc(x&Q)&1)){
  int j=pc(x&C)&1,r=j?(C^Q):C;
  assert(!(pc(x&r)&1));
  X[j].push_back(x);y[j].push_back(1^(pc(x&r)>>1&1));
 }
 assert(X[0].size()==256&&X[1].size()==256);
}
bool linear(int c,B S){
 int a[12]={};a[0]=4095|(((pc(c?(C^Q):C)>>1)&1)<<12);
 for(int i=S._Find_first();i<256;i=S._Find_next(i)){
  int x=X[c][i]|(y[c][i]<<12);
  for(int j=0;j<12;j++)if(x>>j&1){if(a[j])x^=a[j];else{a[j]=x;x=0;break;}}
  if(x)return false;
 }
 return true;
}
int low_pairs(B T0,B U0,B T1,B U1){
 bool a0=linear(0,T0|U0),a1=linear(1,T1|U1);
 bool b0=T0.none(),b1=T1.none();
 int answer=0;
 for(int x=0;x<8;x++)for(int y=0;y<8;y++){
  if(((x^y)>>1&1)!=(1^(y>>2&1)))continue;
  bool a=pc(x&3)&1,b=pc(y&7)&1;
  if((a?b0:a0)&&(b?b1:a1))answer++;
 }
 return answer;
}
}
#endif
