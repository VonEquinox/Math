#define main unused_pair24
#include "t11_pair_grid24.cpp"
#undef main
#include "t11_active_exact.hpp"
int P4[4];long long n0=0,n1=0,n2=0,n3=0;
void go(int k,int s,array<B,4> a){
 if(k==4){
  ++n0;
  B f=a[0]&a[1]&a[2]&a[3];
  if(__builtin_popcount(f)!=4)return;
  ++n1;
  if(!possible_flow(f))return;
  ++n2;bool yes=false;
  // Set first shape (minimum) upper-left by original slot reordering.
  for(int i=1;i<4;i++)for(int j=1;j<4;j++)if(i!=j){
   int a=P4[0],b=P4[i],c=P4[j],d=P4[6-i-j];
   auto A=ts[a],B0=ts[b],C0=ts[c],D0=ts[d];
   X U{a,b,~(A.r|B0.r),A.r&~B0.r,B0.r&~A.r,{}};
   X V{c,d,~(C0.r|D0.r),C0.r&~D0.r,D0.r&~C0.r,{}};
   if(cmp(U,V)){yes=true;cout<<f<<" "<<A.m<<" "<<B0.m<<" "<<C0.m<<" "<<D0.m<<"\n";}
  }
  n3+=yes;return;
 }
 for(int i=s;i<=int(ts.size())-4+k;i++){
  P4[k]=i;array<B,4>b;for(int j=0;j<4;j++)b[j]=a[j]|ts[i].c[j];go(k+1,i+1,b);
 }
}
int main(){
 cin>>ns>>nc;for(auto &e:K6)cin>>e.first>>e.second;
 for(int i=0;i<ns;i++){T a;cin>>a.m>>a.r;for(auto&b:a.c)cin>>b;cin>>a.sh;if(a.sh)ts.push_back(a);}
 assert(ts.size()==62);rawrules();go(0,0,{});
 cerr<<"exact four true shared types "<<n0<<" may cover four "<<n1<<" pure K6 flow "<<n2<<" compatible 2x2 "<<n3<<"\n";
}
