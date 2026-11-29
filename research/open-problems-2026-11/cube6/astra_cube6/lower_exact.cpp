// Exact integer search for the residual degree-4 and degree-2 Walsh equations.
// Input order: orbit, ordinal, 35 residual triple capacities, 21 residual pair quantities.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>
using namespace std;
using u32=uint32_t;
using uv=uint64_t;
array<int,35> tm; array<int,21> em; int ei[128],ti[128];
int e5[21][5], et[35][3]; int a5[21][5], ystar[21][5]; 
int zstar[35][4], zmembers[35][4]; u32 einQ[35];
int minimum(int e,const array<int,35>&d){int mn=99;for(int s:e5[e])mn=min(mn,d[s]);return mn;}
void init(){
 int n=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){int m=(1<<i)|(1<<j);em[n]=m;ei[m]=n++;}
 n=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int k=j+1;k<7;k++){int m=(1<<i)|(1<<j)|(1<<k);tm[n]=m;ti[m]=n++;}
 for(int i=0;i<21;i++){
   int b=0;for(int j=0;j<7;j++)if(!(em[i]>>j&1)){
    a5[i][b]=j;e5[i][b]=ti[em[i]|(1<<j)];u32 s=0;
    for(int k=0;k<7;k++)if(k!=j && !(em[i]>>k&1))s|=1u<<ei[(1<<j)|(1<<k)];
    ystar[i][b++]=s;
   }
 }
 for(int s=0;s<35;s++){
  int n=0;for(int e=0;e<21;e++)if((em[e]&tm[s])==em[e])et[s][n++]=e;
  n=0;int Q=127^tm[s];for(int j=0;j<7;j++)if(Q>>j&1){
   int st=0;for(int i=0;i<7;i++)if(i!=j && Q>>i&1)st|=1u<<ei[(1<<i)|(1<<j)];
   zstar[s][n]=st;zmembers[s][n++]=j;einQ[s]|=st;
  }
 }
}
using A35=array<int,35>;using A21=array<int,21>;
struct Search{
 int YY[21][5]={},ZZ[35][4]={};A21 EE={};
 uint64_t nodes=0,completed=0,orientnodes=0,modpass=0; bool sol=false;
 struct Basis{u32 v[21]={};void add(u32 x){while(x){int j=31-__builtin_clz(x);if(!v[j]){v[j]=x;return;}x^=v[j];}}bool has(u32 x)const{while(x){int j=31-__builtin_clz(x);if(!v[j])return false;x^=v[j];}return true;}};
 struct ZOpt{int g[4];A21 hits={};u32 sign=0;};
 vector<vector<ZOpt>> opts; vector<Basis> bases;vector<int> items; vector<u32> fixed; vector<A21> cap;
 bool ori(int h,const A21& d,u32 need){
  ++orientnodes;
  if(!bases[h].has(need^fixed[h]))return false;
  for(int e=0;e<21;e++)if(d[e]+cap[h][e]<0)return false;
  if(h==(int)items.size()){
   for(int e=0;e<21;e++) {if(d[e]<0||(d[e]&1))return false; EE[e]=d[e]/2;}return true;
  }
  int r=items[h];
  for(auto &v:opts[h]){
   A21 d1=d;for(int e=0;e<21;e++)d1[e]+=v.hits[e];
   if(ori(h+1,d1,need^v.sign)){copy(v.g,v.g+4,&ZZ[r][0]);return true;}
  }return false;
 }
 bool orient(const A35& z,const A21& d){
  ++completed; A21 d0=d;items.clear();
  for(int r=0;r<35;r++)if(z[r]){
   items.push_back(r);u32 m=einQ[r];while(m){int i=__builtin_ctz(m);m&=m-1;d0[i]-=z[r];}
  }
  int n=items.size();u32 need=0;
  for(int e=0;e<21;e++){if(d0[e]&1)return false;d0[e]/=2;if(d0[e]&1)need|=1u<<e;}
  // Each unit distributed to one vertex of a quartet; four star parities form one GF(2)^2 affine coset.
  bases.assign(n+1,Basis{});fixed.assign(n+1,0);cap.assign(n+1,A21{});
  for(int h=n-1;h>=0;h--){
   int r=items[h];bases[h]=bases[h+1];fixed[h]=fixed[h+1]^(z[r]%2?zstar[r][0]:0);cap[h]=cap[h+1];
   for(int j=1;j<4;j++)bases[h].add(zstar[r][0]^zstar[r][j]);
   u32 m=einQ[r];while(m){int i=__builtin_ctz(m);m&=m-1;cap[h][i]+=z[r];}
  }
  if(!bases[0].has(need^fixed[0]))return false; ++modpass;
  opts.assign(n,{});for(int h=0;h<n;h++){
   int r=items[h];for(int a=0;a<=z[r];a++)for(int b=0;a+b<=z[r];b++)for(int c=0;a+b+c<=z[r];c++){
    ZOpt o{};o.g[0]=a;o.g[1]=b;o.g[2]=c;o.g[3]=z[r]-a-b-c;
    for(int u=0;u<4;u++)if(o.g[u]){u32 m=zstar[r][u];if(o.g[u]&1)o.sign^=m;while(m){int e=__builtin_ctz(m);m&=m-1;o.hits[e]+=o.g[u];}}
    opts[h].push_back(o);
   }
  }return ori(0,d0,need);
 }
 // Saturate one previously unclosed triple. Filling units Y affecting it in nondecreasing
 // (edge,centre) order is exhaustive and eliminates equivalent permutations.
 struct Yopt {int e,b,c;};
 void fill(int r, const vector<Yopt>& op, int start, u32 active, A35&d,A21&d2){
  if(sol)return;
  if(d[r]%3==0){ dfs(active,d,d2);if(sol)return; }
  for(int h=start;h<(int)op.size();h++){
    auto [e,b,c]=op[h];if(d[r]<c || d[e5[e][b]]<2)continue;
    bool ok=true;for(auto s:e5[e])if(d[s]<1){ok=false;break;}if(!ok)continue;
    for(int s:e5[e])--d[s];d[e5[e][b]]--;u32 m=ystar[e][b];for(u32 h=m;h;h&=h-1)++d2[__builtin_ctz(h)];
    ++YY[e][b];fill(r,op,h,active,d,d2);if(sol)return;--YY[e][b];
    for(int s:e5[e])++d[s];d[e5[e][b]]++;for(u32 h=m;h;h&=h-1)--d2[__builtin_ctz(h)];
  }
 }
 void dfs(u32 active,A35& d,A21& d2){
  ++nodes; // edges incident to any empty residual triple cannot contribute.
  // Also remove an edge with no possible distinguished centre.
  u32 tmp=active;
  for(;tmp;tmp&=tmp-1){int e=__builtin_ctz(tmp);bool have=false,ok=true;for(int r:e5[e]){if(d[r]==0){ok=false;break;}if(d[r]>=2)have=true;}if(!ok||!have)active^=1u<<e;}
  int best=-1,score=100000000; vector<Yopt> bestop;
  for(int r=0;r<35;r++){
    if(!d[r])continue;
    // Count possible row fillings by unbounded coin change, relaxed over other rows; capped.
    int c1=0,c2=0;u32 es=0;
    for(int e:et[r])if((1u<<e)&active){es|=1u<<e;for(int b=0;b<5;b++)if(d[e5[e][b]]>=2)
       (e5[e][b]==r?c2:c1)++;}
    if(!es){if(d[r]%3)return;continue;}
    int w=d[r];int ways[14]={1};if(w>=14)abort();
    for(int a=0;a<c1;a++)for(int j=1;j<=w;j++)ways[j]=min(10000000,ways[j]+ways[j-1]);
    for(int a=0;a<c2;a++)for(int j=2;j<=w;j++)ways[j]=min(10000000,ways[j]+ways[j-2]);
    int sc=0;for(int j=w;j>=0;j-=3)sc+=ways[j];
    if(!sc)return;
    if(sc<score){score=sc;best=r;bestop.clear();
     for(int e:et[r])if(active>>e&1)for(int b=0;b<5;b++)if(d[e5[e][b]]>=2)bestop.push_back({e,b,(e5[e][b]==r?2:1)});
    }
  }
  if(best<0){A35 z;for(int r=0;r<35;r++){if(d[r]%3)return;z[r]=d[r]/3;}if(orient(z,d2))sol=true;return;}
  for(int e:et[best])active&=~(1u<<e);
  fill(best,bestop,0,active,d,d2);
 }
};
int main(int ac,char**av){init(); if(ac<2)return 1;ifstream f(av[1]); int id,i,lo=ac>2?atoi(av[2]):0,hi=ac>3?atoi(av[3]):10000000;int q=0;uint64_t n=0,c=0,s=0,passes=0;int answer=0;
 while(f>>id>>i){ A35 d;A21 d2;for(auto&x:d)f>>x;for(auto&x:d2)f>>x;if(q<lo||q>=hi){q++;continue;}
  Search h;h.dfs((1u<<21)-1,d,d2);
  n+=h.nodes;c+=h.completed;s+=h.orientnodes;passes+=h.modpass;
  if(h.sol){cout<<"SAT "<<id<<" "<<i<<endl;for(int e=0;e<21;e++)for(int b=0;b<5;b++)if(h.YY[e][b])cout<<"Y "<<em[e]<<" "<<a5[e][b]<<" "<<h.YY[e][b]<<endl;
   for(int t=0;t<35;t++)for(int b=0;b<4;b++)if(h.ZZ[t][b])cout<<"Z "<<tm[t]<<" "<<zmembers[t][b]<<" "<<h.ZZ[t][b]<<endl;
   for(int e=0;e<21;e++)if(h.EE[e])cout<<"E "<<em[e]<<" "<<h.EE[e]<<endl;answer=1;break;}
  if((q-lo)%100==0||ac>4)cout<<"excluded "<<q<<" "<<id<<" "<<i<<" "<<h.nodes<<" "<<h.completed<<" "<<h.modpass<<" "<<h.orientnodes<<endl;
  q++;
 }cout<<"TOTAL "<<q-lo<<" "<<n<<" "<<c<<" "<<passes<<" "<<s<<" "<<answer<<endl;return 0;
}
