#include "t11_active_exact.hpp"
#include <array>
#include <unordered_map>
#include <vector>
using namespace std;using U=uint64_t;
B P[30],N[30],H[23],Map[30],N6[30],SR[30],C0[15],rh[32],SM[30],endpt[30];
unordered_map<U,B>Cal;unordered_map<B,bool>flow;
B dom(B b,B q){
 U key=(U(b)<<32)|q;auto it=Cal.find(key);if(it!=Cal.end())return it->second;
 B t=0;while(t!=b){t=b;for(B z=ALL30^q;z;z&=z-1){int j=__builtin_ctz(z);if(!(b&P[j]))b&=~N[j];if(!(b&N[j]))b&=~P[j];}}
 if(!b||!active(b,q))b=0;if(Cal.size()>1500000)Cal.clear();return Cal[key]=b;
}
bool pure(B f){auto it=flow.find(f);if(it!=flow.end())return it->second;return flow[f]=possible_flow(f);}
B nodes(B f){B h=0;for(B t=f;t;t&=t-1)h|=N6[__builtin_ctz(t)];return h;}
int nS,nb;
vector<B>cov;
B can(B R){B a=0;for(B v=R;v;v&=v-1)a|=rh[__builtin_ctz(v)];return a;}
B Q0;
bool ensure(B f,B X,int s){
 B p=f&~(cov[X&Q0]);
 if(!p)return true;
 if(__builtin_popcount(p)<=s)return true;
 if(!s)return false;
 B v=0;for(B q=p;q;q&=q-1)v|=SM[__builtin_ctz(q)];v&=Q0&~X;
 for(B z=v;z;z&=z-1){B u=z&(-z);auto next=X|u;B y=f&~cov[next&Q0];
  if(__builtin_popcount(y)<__builtin_popcount(p)&&ensure(f,next,s-1))return true;
  // Every particular newly shared basis endpoint might need its mate;
  // state search below also allows steps not improving immediately.
  if(__builtin_popcount(y)==__builtin_popcount(p)&&s>=2&&ensure(f,next,s-1))return true;
 }
 return false;
}
long long graph=0,a0=0,a1=0,a2=0,a3=0,a4=0,last=0;
B allowedB[30];
B possible_active(B b,B q){
 B t=0;while(t!=b){t=b;for(B z=ALL30^q;z;z&=z-1){int j=__builtin_ctz(z);if(!(b&P[j]))b&=~N[j];if(!(b&N[j]))b&=~P[j];}}
 // Calculate all potentially nonzero A rows, not require every one in q.
 B z=can(b)&q;
 // Real sign propagation for mandatory zero rows outside q, then touch
 // mask; using only a broader necessary set cannot cause false exclusion.
 return z;
}
void work(B T,B out,int extra){
 B o=T&out,ds=0;int sp=extra-__builtin_popcount(T^o);if(sp<0)return;++a0;
 int j=__builtin_ctz(T),k=__builtin_ctz(T^(1u<<j)); B u0=SR[j],u1=SR[k];
 for(B u=o;u;u&=u-1)ds|=endpt[__builtin_ctz(u)];
 B av=((1u<<nb)-1)^ds;
 B elig=0,hope=can(u0)&can(u1)&~T;
 if(__builtin_popcount(hope)<9)return;++a1;
 for(B u=av;u;u&=u-1){int n=__builtin_ctz(u);if(dom(H[n],T))elig|=1u<<n;else {
   B a=can(H[n]&u0),b=can(H[n]&u1);if(!(a>>k&1))a=0;if(!(b>>j&1))b=0;hope&=(a|b);
  }
 }
 if(__builtin_popcount(elig)<9-sp||__builtin_popcount(hope)<9)return;++a2;
 B old=0;
 while(hope!=old){
  old=hope;
  B sa=possible_active(u0,hope|(1u<<k)),sb=possible_active(u1,hope|(1u<<j));
  if(!(sa>>k&1)||!(sb>>j&1))return;
  hope&=sa&sb;
  for(B u=av&~elig;u;u&=u-1){
   int n=__builtin_ctz(u);
   B a=possible_active(H[n]&u0,hope|(1u<<k)),b=possible_active(H[n]&u1,hope|(1u<<j));
   if(!(a>>k&1))a=0;if(!(b>>j&1))b=0;hope&=(a|b);
  }
 }
 if(__builtin_popcount(hope)<9)return;++a3;
 for(B v=hope;v;v=(v-1)&hope){
  if(__builtin_popcount(v)!=9||nodes(v|T)!=63||!possible_flow(v,j)||!dom(u0,v|(1u<<k))||!dom(u1,v|(1u<<j)))continue;
  ++a4;
  B AB=0,D=0;B F=v|T;
  for(B u=av;u;u&=u-1){int n=__builtin_ctz(u); B add=u&(-u);
   bool h=dom(H[n]&u0,v|(1u<<k)),g=dom(H[n]&u1,v|(1u<<j));
   if(h&&g)AB|=add;
   if((h||g)&&dom(H[n],F))D|=add;
  }
  B possLong=AB|D;
  if((possLong|elig)!=av||__builtin_popcount(av&~possLong)>9)continue;
  B must=av&~possLong,free=elig&~must;
  for(B u=free;;u=(u-1)&free){B X=must|u;int s=9-__builtin_popcount(X);if(0<=s&&s<=sp){
   B lf=av^X; int extraLong=13-__builtin_popcount(lf);assert(extraLong>=0);
   if((__builtin_popcount(lf&AB)+extraLong<7)||(__builtin_popcount(lf&D)+extraLong<7)||(!extraLong&&!(lf&AB&D))){if(!u)break;continue;}
   B targ=v;
   for(B r=v;r;r&=r-1){int j=__builtin_ctz(r);if((endpt[j]&X)==endpt[j])targ^=1u<<j;}
   if(ensure(targ,X,s)){++last;cout<<graph<<" "<<T<<" "<<v<<" "<<X<<" "<<(av^X)<<" "<<s<<"\n";}
  }if(!u)break;}
 }
}

int main(){
 setup();for(int j=0;j<30;j++){
  auto[i,k]=K6[j];N6[j]=1u<<i|1u<<k;
  for(int k=0;k<32;k++)if(AA[j][k]){(AA[j][k]>0?P[j]:N[j])|=1u<<k;rh[k]|=1u<<j;}
 }
 cin>>nS;for(B&u:Map)cin>>u;for(int i=0;i<nS;i++)cin>>C0[i];for(B&s:SR)cin>>s;int Ntot,nt;cin>>Ntot>>nt;vector<B>T(nt);for(B&u:T)cin>>u;
 for(B J=0;J<(1u<<nS);J++){
  int p=__builtin_popcount(J);B out=0;
  for(int j=0;j<30;j++)if(!Map[j]||(Map[j]&J)!=Map[j])out|=1u<<j;
  nb=p+__builtin_popcount(out);if(nb>Ntot)continue;++graph;
  int extra=Ntot-nb;assert(extra<=5);vector<int>lab;for(B u=J;u;u&=u-1)lab.push_back(__builtin_ctz(u));
  Q0=(1u<<p)-1;
  for(int k=0;k<p;k++)H[k]=C0[lab[k]];
  int n=p;
  for(int j=0;j<30;j++){
   if(out>>j&1){SM[j]=0;endpt[j]=1u<<n;H[n++]=SR[j];continue;}
   B m=0;for(int k=0;k<p;k++)if(Map[j]>>lab[k]&1)m|=1u<<k;assert(__builtin_popcount(m)==2);SM[j]=endpt[j]=m;
  }
  cov.assign(1u<<p,0);for(B k=0;k<=Q0;k++)for(int j=0;j<30;j++)if(SM[j]&&(SM[j]&k)==SM[j])cov[k]|=1u<<j;
  assert(n==nb);
  for(B t:T)work(t,out,extra);
  cerr<<"physical slope J "<<J<<" basebudget "<<nb<<" at graph "<<graph<<" candidates "<<a0<<" med touches "<<a1<<" long/big touches "<<a2<<" calibrated closure "<<a3<<" pure "<<a4<<" survive "<<last<<"\n";
 }
 cerr<<"end all "<<graph<<" left7 9/1/1 graphic sets "<<a0<<" closure "<<a3<<" pure "<<a4<<" leaves "<<last<<"\n";
}
