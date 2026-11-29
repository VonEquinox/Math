#pragma once
#include <cstdint>
#include <algorithm>
#include <cassert>
#include <climits>
#include <iostream>
#include <vector>
using B=uint32_t;
const B ALL30=(1u<<30)-1;
int AA[30][32];std::pair<int,int> K6[30];
void setup(){
 for(auto &r:AA)for(auto &a:r)std::cin>>a;
 for(auto &e:K6)std::cin>>e.first>>e.second;
}
int reach(B F,int x){
 int U=1<<x;
 for(int last=0;last!=U;){
  last=U;
  for(B t=F;t;t&=t-1){auto [a,b]=K6[__builtin_ctz(t)];int A=(1<<a)|(1<<b);if(U&A)U|=A;}
 }
 return U;
}
bool possible_flow(B F,int s=-1){
 // s<0: no bridges; else every genuine bridge must separate the
 // two prescribed nonzero boundary nodes and both must connect.
 int a=-1,b=-1;
 if(s>=0){a=K6[s].first;b=K6[s].second;if(!(reach(F,a)>>b&1))return false;}
 for(B t=F;t;t&=t-1){
  int j=__builtin_ctz(t);auto [u,v]=K6[j];int U=reach(F^(1u<<j),u);
  if(U>>v&1)continue;
  if(s<0||((U>>a&1)==(U>>b&1)))return false;
 }
 return true;
}
long long val(__int128_t a,long long b){
 assert(b&&a%b==0);a/=b;
 assert(a>=LLONG_MIN&&a<=LLONG_MAX);return (long long)a;
}
bool active(B R,B F){
 if(!F)return true;if(!R)return false;
 int B0[32];int n=0;for(B t=R;t;t&=t-1)B0[n++]=__builtin_ctz(t);
 long long M[30][32];int d=0,t=0;
 for(B Q=(ALL30^F);Q;Q&=Q-1){
  int j=__builtin_ctz(Q);for(int k=0;k<n;k++)M[d][k]=AA[j][B0[k]];
  ++d;
 }
 t=d;
 for(B Q=F;Q;Q&=Q-1){
  int j=__builtin_ctz(Q);bool z=true;
  for(int k=0;k<n;k++){M[t][k]=AA[j][B0[k]];z&=M[t][k]==0;}
  if(z)return false;
  ++t;
 }
 assert(t==30);
 long long prev=1;int r=0;
 for(int k=0;k<n&&r<d;k++){
  int p=r;while(p<d&&!M[p][k])++p;if(p==d)continue;
  if(p!=r)for(int j=k;j<n;j++)std::swap(M[p][j],M[r][j]);
  long long q=M[r][k];
  for(int i=r+1;i<t;i++){
   auto w=M[i][k];for(int j=k+1;j<n;j++)M[i][j]=val((__int128_t)q*M[i][j]-(__int128_t)w*M[r][j],prev);
   M[i][k]=0;
  }
  prev=q;++r;
 }
 for(int i=d;i<30;i++){
  bool z=true;for(int j=0;j<n;j++)z&=M[i][j]==0;
  if(z)return false;
 }
 return true;
}
bool any_active(B R,B F){
 if(!F)return false;if(!R)return false;
 int B0[32];int n=0;for(B t=R;t;t&=t-1)B0[n++]=__builtin_ctz(t);
 long long M[30][32];int d=0,t=0;
 for(B Q=(ALL30^F);Q;Q&=Q-1){
  int j=__builtin_ctz(Q);for(int k=0;k<n;k++)M[d][k]=AA[j][B0[k]];
  ++d;
 }
 t=d;
 for(B Q=F;Q;Q&=Q-1){
  int j=__builtin_ctz(Q);bool z=true;
  for(int k=0;k<n;k++){M[t][k]=AA[j][B0[k]];z&=M[t][k]==0;}
  ++t;
 }
 assert(t==30);
 long long prev=1;int r=0;
 for(int k=0;k<n&&r<d;k++){
  int p=r;while(p<d&&!M[p][k])++p;if(p==d)continue;
  if(p!=r)for(int j=k;j<n;j++)std::swap(M[p][j],M[r][j]);
  long long q=M[r][k];
  for(int i=r+1;i<t;i++){
   auto w=M[i][k];for(int j=k+1;j<n;j++)M[i][j]=val((__int128_t)q*M[i][j]-(__int128_t)w*M[r][j],prev);
   M[i][k]=0;
  }
  prev=q;++r;
 }
 for(int i=d;i<30;i++){
  bool z=true;for(int j=0;j<n;j++)z&=M[i][j]==0;
  if(!z)return true;
 }
 return false;
}
