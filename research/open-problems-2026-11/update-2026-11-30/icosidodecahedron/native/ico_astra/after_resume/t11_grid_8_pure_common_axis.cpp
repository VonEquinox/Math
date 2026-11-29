#include <iostream>
#include <cstdint>
#include <vector>
#include <array>
#include <map>
#include <algorithm>
using namespace std;using B=uint32_t;const B FULL=(1u<<30)-1;
B P[30],N[30],V[30];
int first(B a){return __builtin_ctz(a);}
bool touch(B h,B f){for(B p=f;p;p&=p-1){int j=first(p);if(!(h&(P[j]|N[j])))return false;}return true;}
B trim(B h,B f){
 B z=h^1;while(z!=h){z=h;for(B p=f;p;p&=p-1){int j=first(p);if(!(h&P[j]))h&=~N[j];if(!(h&N[j]))h&=~P[j];}}
 return h;
}
B nodes(B f){B v=0;while(f){v|=V[first(f)];f&=f-1;}return v;}
int main(){
 for(int j=0;j<30;j++)cin>>P[j]>>N[j];for(auto&v:V)cin>>v;
 int n;cin>>n;vector<B>F(n);for(auto&v:F)cin>>v;
 int g;cin>>g;map<int,long long>a,b,c,d;
 for(int i=0;i<g;i++){
  B S;array<B,6>R;cin>>S;for(auto&z:R)cin>>z;
  for(B f:F){int k=__builtin_popcount(f);if(f&S)continue;++a[k];if(nodes(f|S)!=63)continue;++b[k];
   if(!all_of(R.begin(),R.end(),[&](B h){return touch(h,f);}))continue;++c[k];
   array<B,6>Q;transform(R.begin(),R.end(),Q.begin(),[&](B h){return trim(h,FULL^f);});
   if(!all_of(Q.begin(),Q.end(),[&](B h){return touch(h,f);}))continue;++d[k];
   cout<<S<<" "<<f;for(B h:Q)cout<<" "<<h;cout<<"\n";
  }
 }
 cerr<<"pure noncoplanar proper-eight geometries "<<g<<"; disjoint small 3/4 "<<a[3]<<"/"<<a[4]<<" six nodes "<<b[3]<<"/"<<b[4]<<" touch "<<c[3]<<"/"<<c[4]<<" exact zero-row propagation "<<d[3]<<"/"<<d[4]<<"\n";
}
