#include "t11_active_exact.hpp"
#include <array>
#include <unordered_map>
using namespace std;using U=uint64_t;
B P[30],N[30],H[13],Z[1<<13],SR[30];constexpr B ALL13=(1u<<13)-1;
unordered_map<U,B>Cal;
B dom(B b,B q){
 U key=(U(b)<<32)|q;auto it=Cal.find(key);if(it!=Cal.end())return it->second;
 B t=0;while(t!=b){t=b;for(B z=ALL30^q;z;z&=z-1){int j=__builtin_ctz(z);if(!(b&P[j]))b&=~N[j];if(!(b&N[j]))b&=~P[j];}}
 if(!b||!active(b,q))b=0;if(Cal.size()>1000000)Cal.clear();return Cal[key]=b;
}
long long a0=0,a1=0,a2=0,a3=0,a4=0,a5=0,a6=0;
bool check(int s,int t,B f){
 B A=SR[s],B0=SR[t],dB=f|(1u<<t),dC=f|(1u<<s),F=dB|dC;
 B EB=0,EC=0,ED=0;
 for(int i=0;i<13;i++){
  if(dom(A&H[i],dB))EB|=1u<<i;
  if(dom(B0&H[i],dC))EC|=1u<<i;
  if(dom(H[i],F))ED|=1u<<i;
 }
 B both=EB&EC;
 if(__builtin_popcount(both)<7||__builtin_popcount(ED)<7)return false;++a0;
 Z[0]=~B(0);for(B b=1;b<=ALL13;b++)Z[b]=Z[b&(b-1)]&H[__builtin_ctz(b)];
 for(B d=ED;d;d=(d-1)&ED)if(__builtin_popcount(d)==7){
  B abc=ALL13^d;
  if((abc&both)!=abc||!(d&both))continue;
  ++a1;
  if(!dom(Z[d],F))continue;++a2;
  B bit=abc&(-abc);
  for(B v=abc;v;v=(v-1)&abc)if((v&bit)&&__builtin_popcount(v)==3){
   B a[2]={dom(A&Z[v],dB),dom(A&Z[abc^v],dB)}, b[2]={dom(B0&Z[v],dC),dom(B0&Z[abc^v],dC)};
   if(!a[0]||!a[1]||!b[0]||!b[1]||(a[0]|a[1])!=A||(b[0]|b[1])!=B0)continue;++a3;
   for(B u=d&both;u;u&=u-1){
    B v=u&(-u),D=d^v;
    for(B w=D&EB;w;w=(w-1)&(D&EB))if(__builtin_popcount(w)==3&&((D^w)&EC)==(D^w)){
     ++a4;
     int c=__builtin_ctz(v);
     for(int BDC=0;BDC<4;BDC++)for(int L=0;L<4;L++){
      B x[2]={a[0],a[1]},y[2]={b[0],b[1]};
      x[BDC&1]&=H[c];y[BDC>>1]&=H[c]; x[L&1]&=Z[w];y[L>>1]&=Z[D^w];
      if((x[0]|x[1])!=A||(y[0]|y[1])!=B0)continue;++a5;
      for(B &r:x)r=dom(r,dB);for(B &r:y)r=dom(r,dC);
      if(!x[0]||!x[1]||!y[0]||!y[1]||(x[0]|x[1])!=A||(y[0]|y[1])!=B0)continue;
      ++a6;return true;
     }
    }
   }
  }
 }
 return false;
}
int main(){
 setup();for(int j=0;j<30;j++)for(int k=0;k<32;k++)if(AA[j][k])(AA[j][k]>0?P[j]:N[j])|=1u<<k;
 for(B&r:SR)cin>>r;int m;cin>>m;int kept=0;
 for(int j=0;j<m;j++){
  B T,F;cin>>T>>F;for(B&b:H)cin>>b;int s=__builtin_ctz(T),t=__builtin_ctz(T^(1u<<s));
  if(check(s,t,F)){++kept;cout<<j<<" "<<T<<" "<<F;for(B h:H)cout<<" "<<h;cout<<"\n";}
 }
 cerr<<"B/C direct total "<<m<<" available typed "<<a0<<" D-choice "<<a1<<" true D "<<a2<<" ABC pairing "<<a3<<" D 1+3+3 "<<a4<<" native budget "<<a5<<" simultaneous "<<a6<<" final "<<kept<<"\n";
}
