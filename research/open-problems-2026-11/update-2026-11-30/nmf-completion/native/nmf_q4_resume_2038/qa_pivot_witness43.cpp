#include <algorithm>
#include <cassert>
#include <cstdio>
#include <numeric>
#include <random>
#include <utility>
#include <vector>
using namespace std;
int P,Q;vector<int>R,C,d,e;int bc(unsigned m){return __builtin_popcount(m);}
struct UF{int p[200],v[200]={};UF(){iota(p,p+200,0);}pair<int,int>root(int x){int q=0;while(x!=p[x])q^=v[x],x=p[x];return{x,q};}};
namespace tight43{inline bool force(UF&f,int a,int b,int w,bool&change){auto [x,p]=f.root(a);auto[y,q]=f.root(b);if(x==y)return(p^q)==w;f.p[x]=y;f.v[x]=w^p^q;change=true;return true;}}
#include "pivot_witness43.hpp"
int main(){mt19937 gen(224167);long long cases=0,good=0,hole=0,exactcells=0,pr=0,forced=0;
 for(int it=0;it<100000;it++){P=5+gen()%5;Q=5+gen()%5;int H=2+gen()%(P-1);int mat[16][16]{},signs[200]{};R.assign(P,0);C.assign(Q,0);d.assign(P,0);e.assign(Q,0);int pct=40+gen()%40,positive=25+gen()%50;
  for(int i=0;i<P;i++)for(int j=0;j<Q;j++){int a=(gen()%100<pct)?(gen()%100<positive?1+gen()%9:0):-1;mat[i][j]=a;signs[i*Q+j]=a>0;if(a<0)continue;d[i]++;e[j]++;if(i<H)R[i]|=1<<j,C[j]|=1<<i;}
  bool can=true;for(int i=0;i<P;i++)for(int j=0;j<Q;j++)if(mat[i][j]<0&&d[i]+e[j]>=8){
   int scale=1;bool block=false;for(int a=0;a<P;a++)if(mat[a][j]>0)for(int b=0;b<Q;b++)if(mat[i][b]>0){if(mat[a][b]==0)block=true;scale=max(scale,1+mat[a][j]*mat[i][b]);}
   if(block)continue;can=false;hole++;
   for(int a=0;a<P;a++)for(int b=0;b<Q;b++)if(mat[a][b]>=0){int u=a==i?scale:max(0,mat[a][j]),v=b==j?scale:max(0,mat[i][b]);int rem=mat[a][b]*scale-u*v;assert(rem>=0);if(a==i||b==j||!mat[a][b])assert(!rem);else assert(rem>0);exactcells++;}
  }
  UF f;int count=gen()%(H*Q+1),inf=0;bool ch=false;for(int k=0;k<count;k++){int x=gen()%(P*Q+1),y=gen()%(P*Q+1);int z=P*Q;
   if((x!=z&&(x/Q>=H||mat[x/Q][x%Q]<0)) || (y!=z&&(y/Q>=H||mat[y/Q][y%Q]<0)))continue;
   bool ok=tight43::force(f,x,y,signs[x]^signs[y],ch);assert(ok);}
  bool o=pivot43::run(H,f,inf);if(!o)pr++;forced+=inf;if(can){good++;assert(o);for(int k=0;k<=P*Q;k++){auto a=f.root(k);assert((signs[k]^signs[a.first])==a.second);}}cases++;
 }printf("PASS random signed full completions %lld, all high pivots blocked %lld all retained; unblocked pivots %lld exact integer-scaled residual cells %lld; prefix exclusions %lld inference passes %lld\n",cases,good,hole,exactcells,pr,forced);}
