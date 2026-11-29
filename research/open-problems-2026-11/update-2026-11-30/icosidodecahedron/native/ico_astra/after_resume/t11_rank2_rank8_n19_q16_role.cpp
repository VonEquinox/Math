#include "t11_active_exact.hpp"
#include <unordered_map>
#include <array>
using namespace std;using U=uint64_t;
int heads[16],need[8];B P[30],N[30],R[32],SR[30],N6[30];
unordered_map<U,B>cache;
B can(B r){B p=0;for(B u=r;u;u&=u-1)p|=R[__builtin_ctz(u)];return p;}
B zero(B x,B q){
 B t=0;
 while(t!=x){t=x;B v=0;for(B z=ALL30^q;z;z&=z-1){int j=__builtin_ctz(z);if(!(x&P[j]))v|=N[j];if(!(x&N[j]))v|=P[j];}x&=~v;}
 return x;
}
B dom(B r,B q){U v=(U(r)<<32)|q;auto it=cache.find(v);if(it!=cache.end())return it->second;r=zero(r,q);if(!r||!active(r,q))r=0;return cache[v]=r;}
B nodes(B f){B x=0;for(B v=f;v;v&=v-1)x|=N6[__builtin_ctz(v)];return x;}
int hfilter[3]={9,4,6};
struct Mark{bool b;B s,l;};
Mark a[16];
bool hall(B cand){
 int H[8]={};
 for(int h=0;h<16;h++){
  auto [b,s,l]=a[h];int m=!!b|((!!(s&cand))<<1)|((!!(l&cand))<<2);
  if(cand>>heads[h]&1)m&=1;
  if(!m)return false;++H[m];
 }
 H[7]+=3;
 for(int u=1;u<8;u++){
  int n=0;for(int c=1;c<8;c++)if(u&c)n+=H[c];
  if(n<need[u])return false;
 }
 return true;
}
int main(){
 setup();for(int j=0;j<30;j++){
  auto[i,k]=K6[j];N6[j]=(1u<<i)|(1u<<k);
  for(int k=0;k<32;k++)if(AA[j][k]){(AA[j][k]>0?P[j]:N[j])|=1u<<k;R[k]|=1u<<j;}
 }
 for(int&j:heads)cin>>j;for(B&h:SR)cin>>h;
 for(int i=1;i<8;i++)for(int j=0;j<3;j++)if(i>>j&1)need[i]+=hfilter[j];
 int n;cin>>n;array<long long,5>pre{},post{},test{};
 for(int l=0;l<n;l++){
  B f;cin>>f;int sz=__builtin_popcount(f),minv=11-sz,roots=0;B allow=ALL30^f,old=0,rr=~B(0),oldr=0;bool go=true;
  ++pre[sz];
  while(old!=allow||oldr!=rr){
   old=allow;oldr=rr;B next=allow;
   for(int i=0;i<16;i++){
    int j=heads[i];B S=SR[j];
    B ms=can(zero(S,allow))&allow;
    B md=can(zero(S&rr,(allow|f)&~(1u<<j)));
    if((md&f)!=f)md=0;
    md&=allow&~(1u<<j);
    if(__builtin_popcount(ms)<minv)ms=0;
    if(__builtin_popcount(md)<minv)md=0;
    bool b=dom(S,f)!=0;
    if(f>>j&1){b=false;md=0;}
    a[i]={b,ms,md};
    if(!b)next&=ms|md;
    if(!b&&!ms){rr&=S;next&=~(1u<<j);}
   }
   allow=next;
   for(B p=next;p;p&=p-1){B j=p&(-p);++test[sz];if(!hall(j))allow&=~j;}
   if(__builtin_popcount(allow)<minv||nodes(allow|f)!=63){go=false;break;}
  }
  if(go){++post[sz];cout<<sz<<" "<<f<<" "<<allow<<" "<<rr<<"\n";}
 }
 for(int s=2;s<=4;s++)cerr<<"physical small size "<<s<<" initial "<<pre[s]<<" target decisions "<<test[s]<<" remains "<<post[s]<<"\n";
}
