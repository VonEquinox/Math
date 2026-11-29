#include "signed_cube_profiles.hpp"
#include <cstdio>
#include <vector>
#include <random>
int main(){std::mt19937 pr(77123);
 for(int d=2;d<=8;d++){
  int L=d*(d-1)/2,W=1<<L;std::vector<unsigned>cut(1<<d);std::vector<signs8::F>base(1<<d);
  for(int m=0;m<(1<<d);m++){int t=__builtin_popcount((unsigned)m);base[m].tot=2*t*(d-t)+t*(t-1)/2;for(int j=0;j<d;j++)base[m].u[j]=m>>j&1?2*d-1-t:2*t;
   for(int j=1,k=0;j<d;j++)for(int i=0;i<j;i++,k++)if(((m>>j)^(m>>i))&1)cut[m]|=1<<k;}
  int N=(d<=7?W:250000),good=0;
  for(int a=0;a<N;a++){unsigned G=d<=7?a:(a%2?pr()&(W-1):cut[pr()%(1<<d)]&pr());signs8::F v;
   for(int m=0;m<(1<<d);m++)if(!(G&~cut[m])){v.tot=std::max(v.tot,base[m].tot);for(int j=0;j<d;j++)v.u[j]=std::max(v.u[j],base[m].u[j]);}
   auto x=signs8::calc(d,G);assert(x==v);good+=x.tot>=0;}
  std::printf("PASS degree %d xor graphs %d (bipartite %d), all degree/per-vertex score entries identical to exhaustive signage\n",d,N,good);std::fflush(stdout);
 }}
