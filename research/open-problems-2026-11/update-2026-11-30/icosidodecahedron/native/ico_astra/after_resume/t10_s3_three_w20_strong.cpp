#include "t11_active_exact.hpp"
#include <array>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <numeric>
#include <cstdio>
using namespace std; using U=uint64_t;using State=array<B,10>;
B PP[30],NN[30],d[10],hi[20],lo[20],F[3],K[20];
struct W{array<B,10>f;array<B,19>c,s;};vector<vector<W>> TT;
unordered_map<U,B>C;
B dom(B b,B q){
 U v=(U(b)<<32)|q;auto it=C.find(v);if(it!=C.end())return it->second;
 B t=0;while(t!=b){t=b;for(B z=ALL30^q;z;z&=z-1){int j=__builtin_ctz(z);if(!(b&PP[j]))b&=~NN[j];if(!(b&NN[j]))b&=~PP[j];}}
 if(!b||!active(b,q))b=0;
 if(C.size()>2000000)C.clear();return C[v]=b;
}
long long nodes=0,matchtrue=0,halltrue=0,globalnodes=0;
constexpr B ALL19=(1u<<19)-1,ALL20=(1u<<20)-1;
int exmode=0;long long limGlobal=50000;int cut=0;
B dom0[20];
bool check_los(const W&w,const State&r,B active_pair,const array<int,20>&mp){
 for(B u=active_pair;u;u&=u-1){int g=__builtin_ctz(u);B b=0;for(B v=w.c[mp[g]];v;v&=v-1)b|=r[__builtin_ctz(v)];if((b&lo[g])!=lo[g])return false;}
 return true;
}
bool interv(const W&w,int i,int g,const State&r,State&z){
 z=r;B a=0;
 for(B u=w.c[i];u;u&=u-1){int s=__builtin_ctz(u);z[s]=dom(r[s]&hi[g],d[s]);if(!z[s])return false;a|=z[s];}
 return (a&lo[g])==lo[g];
}
bool hall(const W&w,const State&r,B dest,B unused){
 B adj[20]={};State q;
 for(B t=dest;t;t&=t-1){int j=__builtin_ctz(t);
  for(B a=unused&dom0[j];a;a&=a-1){int i=__builtin_ctz(a);if(interv(w,i,j,r,q))adj[j]|=1u<<i;}
  if(!adj[j])return false;
 }
 int ma[19],jj[20],end=0;fill(ma,ma+19,-1);
 for(B t=dest;t;t&=t-1)jj[end++]=__builtin_ctz(t);
 sort(jj,jj+end,[&](int a,int b){return __builtin_popcount(adj[a])<__builtin_popcount(adj[b]);});
 for(int k=0;k<end;k++){
  B use=0;auto dfs=[&](auto&&dfs,int g)->bool{for(B z=adj[g]&~use;z;z&=z-1){int i=__builtin_ctz(z);if(use>>i&1)continue;use|=1u<<i;if(ma[i]<0||dfs(dfs,ma[i])){ma[i]=g;return true;}}return false;};
  if(!dfs(dfs,jj[k]))return false;
 }
 return true;
}
bool rec(const W&w,const State&r,B marked,B unused,B used,B open0,const array<int,20>&M){
 ++nodes;
 B open=marked;
 if(!open){
  if(!hall(w,r,open0,unused))return false;
  if(!exmode){++halltrue;return true;}
  if(!open0){++matchtrue;return true;}
  if(++globalnodes>limGlobal){++cut;return true;}
  open=open0;
 }
 B best=0;int m=20,j0=-1;State q;
 for(B t=open;t;t&=t-1){int g=__builtin_ctz(t);B z=0;
  for(B u=unused&dom0[g];u;u&=u-1){int i=__builtin_ctz(u);if(interv(w,i,g,r,q)&&check_los(w,q,used,M))z|=1u<<i;}
  int n=__builtin_popcount(z);if(n<m){best=z;m=n;j0=g;if(!n)return false;}
 }
 assert(j0>=0);
 for(B z=best;z;z&=z-1){int i=__builtin_ctz(z);bool ch=interv(w,i,j0,r,q);assert(ch);auto M0=M;M0[j0]=i;
  if(rec(w,q,marked&~(1u<<j0),unused^(1u<<i),used|(1u<<j0),open0^(1u<<j0),M0))return true;
 }
 return false;
}
int main(int argc,char**argv){
 if(argc>1)exmode=stoi(argv[1]);if(argc>2)limGlobal=stoll(argv[2]);
 setup();for(int j=0;j<30;j++)for(int k=0;k<32;k++)if(AA[j][k])(AA[j][k]>0?PP[j]:NN[j])|=1u<<k;
 for(B &x:hi)cin>>x;for(B &x:lo)cin>>x;
 int n;cin>>n;TT.resize(n);
 for(auto&V:TT){int k;cin>>k;V.resize(k);for(auto&w:V){for(B&f:w.f)cin>>f;for(int i=0;i<19;i++){cin>>w.c[i];B s=0;for(B a=w.c[i];a;a&=a-1)s|=w.f[__builtin_ctz(a)];w.s[i]=(7^s);}}}
 int m;cin>>m;long long cand=0,rem=0;array<int,20>M{};int stop=argc>3?stoi(argv[3]):m;
 for(int j=0;j<m&&j<stop;j++){
  int root,s0;cin>>root>>s0;for(B &f:F)cin>>f;B Q[3];for(B&q:Q)cin>>q;
  int bslot=root; // Mandatory calibrated label by index, not by endpoint ID.
  B used=1u<<bslot, marked=Q[0]|Q[1]|Q[2];assert(!(marked&used));
  for(int g=0;g<20;g++){K[g]=0;for(int k=0;k<3;k++)if(Q[k]>>g&1)K[g]|=1u<<k;}
  bool test=false;globalnodes=0;
  for(int r0=0;r0<(int)TT[s0].size();++r0){auto&w=TT[s0][r0];++cand;
   State y;bool ok=true;for(int k=0;k<10;k++){d[k]=0;for(int i=0;i<3;i++)if(w.f[k]>>i&1)d[k]|=F[i];if(!(y[k]=dom(~B(0),d[k]))){ok=false;break;}}
   if(!ok)continue;
   for(int g=0;g<20;g++){dom0[g]=0;for(int i=0;i<19;i++)if((w.s[i]&K[g])==K[g])dom0[g]|=1u<<i;}
   if(rec(w,y,marked,ALL19,0,ALL20^used,M)){++rem;cout<<j<<" "<<r0<<" "<<globalnodes<<"\n";test=true;break;}
  }
  if(j%2000==0)cerr<<"strong W20 J "<<j<<"/"<<m<<" templates "<<cand<<" visits "<<nodes<<" remaining "<<rem<<" cuts "<<cut<<" cache "<<C.size()<<"\n";
 }
 cerr<<"strong W20 N19 physical "<<stop<<" attempts "<<cand<<" visits "<<nodes<<" remaining "<<rem<<" independent matched "<<halltrue<<" full positive support possible "<<matchtrue<<" cut "<<cut<<"\n";
}
