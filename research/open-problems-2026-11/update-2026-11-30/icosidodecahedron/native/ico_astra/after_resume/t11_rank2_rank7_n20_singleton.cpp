#include "t11_active_exact.hpp"
#include <unordered_map>
#include <array>
using namespace std;using U=uint64_t;
B P[30],N[30],H[20];
unordered_map<U,B>C;
B dom(B b,B q){
 U key=(U(b)<<32)|q;auto it=C.find(key);if(it!=C.end())return it->second;
 B t=0;while(t!=b){t=b;for(B z=ALL30^q;z;z&=z-1){int j=__builtin_ctz(z);if(!(b&P[j]))b&=~N[j];if(!(b&N[j]))b&=~P[j];}}
 if(!b||!active(b,q))b=0;return C[key]=b;
}
int main(){
 setup();for(int j=0;j<30;j++)for(int k=0;k<32;k++)if(AA[j][k])(AA[j][k]>0?P[j]:N[j])|=1u<<k;
 for(B&b:H)cin>>b;
 int m,pass=0;cin>>m;
 for(int k=0;k<m;k++){
  B u,f,s,d=0;cin>>u>>f>>s;array<int,4>c;
  for(int i=0,j;i<4;i++){cin>>j;d|=1u<<j;}for(int&j:c)cin>>j;
  assert(!(u&d)&&__builtin_popcount(u)==8);
  B h=~B(0),J=((1u<<20)-1)^(u|d);
  for(B q=J;q;q&=q-1)h&=H[__builtin_ctz(q)];
  B r=dom(h,f|s);
  if(!r)continue;
  ++pass;cout<<u<<" "<<f<<" "<<s<<" "<<d<<" "<<r;
  for(int j:c)cout<<" "<<j;
  cout<<"\n";
 }
 cerr<<"true singleton necessary common eight long shape support "<<m<<" -> "<<pass<<" rank cache "<<C.size()<<"\n";
}
