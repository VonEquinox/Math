#include "t11_active_exact.hpp"
#include <map>
#include <array>
using namespace std;
int main(int argc,char**argv){
 setup();B S[30];for(B&r:S)cin>>r;
 int m;cin>>m;
 map<int,array<long long,9>> C;
 for(int i=0;i<m;i++){
  B D,F; int v;cin>>D>>F>>v;
  int I[4],n=0;for(B t=D;t;t&=t-1)I[n++]=__builtin_ctz(t);
  auto &c=C[D];
  ++c[0];
  if(n==3){
   bool fl=possible_flow(F);
   if(fl){
    ++c[1];
    if(active(S[I[0]]&S[I[1]]&S[I[2]],F)){
     ++c[2];cout<<D<<" "<<F<<" -1 "<<v<<"\n";
    }
   }
   for(int j=0;j<3;j++){
    int s=I[j],a=I[(j+1)%3],b=I[(j+2)%3];
    if(!possible_flow(F,s))continue;
    ++c[3];
    bool r1=active(S[a]&S[b],F|(1u<<s));
    bool r2=active(S[s],F|(1u<<a)|(1u<<b));
    c[4]+=r1;c[5]+=r2;c[6]+=r1&&r2;
    if(r1&&r2)cout<<D<<" "<<F<<" "<<s<<" "<<v<<"\n";
   }
  }else{
   assert(n==2);
   int a=I[0],b=I[1];
   if(possible_flow(F)){
    ++c[1];if(active(S[a]&S[b],F)){++c[2];cout<<D<<" "<<F<<" -1 "<<v<<"\n";}
   }
   if(possible_flow(F,a)){
    ++c[3];
    bool r1=active(S[a],F|(1u<<b)),r2=active(S[b],F|(1u<<a));
    c[4]+=r1;c[5]+=r2;c[6]+=r1&&r2;
    if(r1&&r2)cout<<D<<" "<<F<<" "<<a<<" "<<v<<"\n";
   }
  }
 }
 for(auto &[d,x]:C){cerr<<"gamma "<<d<<":";for(auto q:x)cerr<<" "<<q;cerr<<"\n";}
}
