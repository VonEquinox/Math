#include <cstdio>
#include <cassert>
#include <cstdint>
#include <vector>
#include <algorithm>
using namespace std;struct Terms{int i,j,a,b;int w[8];};struct Case{int side,goal,good,bad,num,demand;int mg=0,mb=0;};int main(){int pp,nt,nk,N;unsigned R[32],pairs[2][16]{};scanf("%d%d%d",&nt,&nk,&N);vector<Terms>T(nt);vector<Case>K(nk);for(auto&v:R)scanf("%u",&v);for(int a=0;a<2;a++)for(int i=0;i<16-a;i++)scanf("%u",&pairs[a][i]);
 for(auto&k:K)scanf("%d%d%d%d%d%d",&k.side,&k.goal,&k.good,&k.bad,&k.num,&k.demand);
 for(auto& t:T){scanf("%d%d%d%d",&t.i,&t.j,&t.a,&t.b);for(int k=0;k<nk;k++)scanf("%d",&t.w[k]);}
 int num=0;for(int j=0;j<N;j++){unsigned c;scanf("%u",&c);if(!c)continue;unsigned r=0;for(int i=0;i<32;i++)if((c&R[i])==c)r|=1u<<i;if(!r)continue;num++;int gone[2]{};for(int s=0;s<2;s++)for(int h=0;h<16-s;h++)gone[s]+=(!(pairs[s][h]&(s?c:r)));int cnt[8]={};
 for(auto&t:T){bool g=((r>>t.i)&(c>>t.j)&1u)||((r>>t.a)&(c>>t.b)&1u);if(g)for(int k=0;k<nk;k++)cnt[k]+=t.w[k];}
 for(int k=0;k<nk;k++){int g=gone[K[k].side]<=K[k].goal;if(g)K[k].mg=max(K[k].mg,cnt[k]);else K[k].mb=max(K[k].mb,cnt[k]);}
 }assert(num==1509714);printf("all %d individual maximal rectangles checked without solver or group quotient\n",num);for(auto&k:K){assert(k.mg==k.good);if(k.bad>=0)assert(k.mb==k.bad);printf("side %d misses<=%d, per-good %d per-other %d, demand %d for %d good > budget %d\n",k.side,k.goal,k.mg,k.mb,k.demand,k.num,k.num*k.mg+(11-k.num)*k.mb);assert(k.demand>k.num*k.mg+(11-k.num)*k.mb);}}
