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
long long a0=0,a1=0,a2=0,a3=0,a4=0,a5=0,a6=0,last=0,graph=0;
void work(B T,B J,B R,int s,int aux){
 ++a0;B F=J;
 B h=~B(0);for(B v=R;v;v&=v-1)h&=H[__builtin_ctz(v)];
 if(!h)return;++a1;
 B p=can(h);if((p&T)!=T||__builtin_popcount(p&~T)<8)return;++a2;
 for(B q=F;q;q&=q-1)if(!dom(H[__builtin_ctz(q)],T))return;
 ++a3;
 B f=0;
 for(int j=0;j<30;j++){
  if(T>>j&1||!(p>>j&1))continue;
  if((endpt[j]&F)==endpt[j]||s>=1)f|=1u<<j;
 }
 if(__builtin_popcount(f)<8)return;++a4;
 B m=~B(0);for(B v=T;v;v&=v-1)m&=SR[__builtin_ctz(v)];
 for(B x=f;x;x=(x-1)&f){
  if(__builtin_popcount(x)!=8||(nodes(x|T)!=63)||!pure(x))continue;
  B targ=x;for(B v=x;v;v&=v-1){int j=__builtin_ctz(v);if((endpt[j]&F)==endpt[j])targ^=1u<<j;}
  if(!ensure(targ,F,s))continue;++a5;
  if(!dom(m,x))continue;++a6;
  B g=dom(h,x|T);if(!g)continue;++last;
  cout<<graph<<" "<<T<<" "<<J<<" "<<R<<" "<<s<<" "<<x<<" "<<g<<"\n";
 }
}
int main(){
 setup();for(int j=0;j<30;j++){
  auto[i,k]=K6[j];N6[j]=1u<<i|1u<<k;
  for(int k=0;k<32;k++)if(AA[j][k]){(AA[j][k]>0?P[j]:N[j])|=1u<<k;rh[k]|=1u<<j;}
 }
 cin>>nS;for(B&u:Map)cin>>u;for(int i=0;i<nS;i++)cin>>C0[i];for(B&s:SR)cin>>s;int nt;cin>>nt;vector<B>T(nt);for(B&u:T)cin>>u;
 for(B J=0;J<(1u<<nS);J++){
  int p=__builtin_popcount(J);B out=0;
  for(int j=0;j<30;j++)if(!Map[j]||(Map[j]&J)!=Map[j])out|=1u<<j;
  nb=p+__builtin_popcount(out);if(nb>23)continue;++graph;
  int extra=23-nb;assert(extra<=3);vector<int>lab;for(B u=J;u;u&=u-1)lab.push_back(__builtin_ctz(u));
  Q0=(1u<<p)-1;
  for(int k=0;k<p;k++)H[k]=C0[lab[k]];
  int n=p;
  for(int j=0;j<30;j++){
   if(out>>j&1){SM[j]=0;endpt[j]=1u<<n;H[n++]=SR[j];continue;}
   B m=0;for(int k=0;k<p;k++)if(Map[j]>>lab[k]&1)m|=1u<<k;assert(__builtin_popcount(m)==2);SM[j]=endpt[j]=m;
  }
  cov.assign(1u<<p,0);for(B k=0;k<=Q0;k++)for(int j=0;j<30;j++)if(SM[j]&&(SM[j]&k)==SM[j])cov[k]|=1u<<j;
  assert(n==nb);
  for(B t:T){
   B o=t&out,ds=0;int sp=extra-__builtin_popcount(t^o);if(sp<0)continue;
   for(B u=o;u;u&=u-1)ds|=endpt[__builtin_ctz(u)];
   B av=((1u<<nb)-1)^ds;
   for(B v=av;v;v=(v-1)&av){int s=8-__builtin_popcount(v);if(s<0||s>sp)continue;work(t,v,av^v,s,sp);}
  }
  cerr<<"physical slope J "<<J<<" basebudget "<<nb<<" at graph "<<graph<<" candidates "<<a0<<" common "<<a1<<" possible active "<<a2<<" short "<<a3<<" etc "<<a5<<" "<<a6<<" survivors "<<last<<"\n";
 }
 cerr<<"end all "<<graph<<" 8/3 left7 N23 graphic sets "<<a0<<" after capacities "<<a5<<" "<<a6<<" leaves "<<last<<"\n";
}
