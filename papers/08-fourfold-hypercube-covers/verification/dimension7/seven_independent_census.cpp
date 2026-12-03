// Standalone projective far-region census. Only Hadamard bounds, integer subset sums, and 7x7 Gaussian rank.
#include <array>
#include <algorithm>
#include <iostream>
#include <vector>
#include <set>
#include <numeric>
#include <cassert>
#include <cstdint>
using namespace std;using H=__uint128_t;using L=long long;using V=array<int,4>;
int a[8],s[128],wt[128],pop[128],sumall;L loops,candidates,checked,total=0;set<V>profiles;int maxw[2],highcount[3],numg=0;int invs[251];
bool rank7(H mask){int B[7][7]={},r=0;while(mask){int x=(uint64_t(mask)?__builtin_ctzll(uint64_t(mask)):64+__builtin_ctzll(uint64_t(mask>>64)));mask&=mask-1;int v[7];for(int i=0;i<7;i++)v[i]=x>>i&1;
 for(int i=0;i<7;i++)if(v[i]){if(!B[i][i]){int z=invs[v[i]];for(int j=i;j<7;j++)B[i][j]=z*v[j]%251;if(++r==7)return true;break;}int z=v[i];for(int j=i;j<7;j++)v[j]=(v[j]-z*B[i][j]%251+251)%251;}}
 return false;}
void visit(){loops++;H masks[33]={};int hits[33]={},weight[33]={},g=0;for(int i=0;i<7;i++)g=gcd(g,a[i]);
 for(int x=1;x<128;x++){int y=s[x];if(y>0&&y<=32){hits[y]++;weight[y]+=wt[x];masks[y]|=H(1)<<x;}}
 int odd=0;for(int i=0;i<7;i++)odd+=(a[i]&1);
 for(a[7]=a[6];a[7]<=14;a[7]++){int t=s[127]+a[7];if(t<=0||(t&1)||t>64)continue;int d=t/2;if(gcd(g,d)!=1||hits[d]<7)continue;int o=odd+(a[7]&1);
 if(hits[d]<=32 && weight[d]<(d%2?149:86))continue;candidates++;if(!rank7(masks[d]))continue;checked++;
 if(o==2&&d==1&&a[0]==0&&a[5]==0&&a[6]==1&&a[7]==1)continue;
 int cap=d%2?153:90;maxw[d%2]=max(maxw[d%2],weight[d]);assert(weight[d]<=cap);
 if(hits[d]>32){assert((o==4&&hits[d]==48)||(o==6&&hits[d]==40)||(o==8&&hits[d]==35));highcount[o/2-2]++;if(hits[d]==48){if(d==1){assert((array<int,8>{a[0],a[1],a[2],a[3],a[4],a[5],a[6],a[7]}==array<int,8>{-1,0,0,0,0,1,1,1}));}else{assert(d==2&&a[0]==0&&a[3]==0&&a[4]==1&&a[7]==1);}}}
 if(weight[d]>=cap-4){V h{};for(int x=1;x<128;x++)if(s[x]==d)h[min(pop[x],8-pop[x])-1]++;if(d%2){assert(d==1&&hits[d]==48);numg++;}else profiles.insert(h);}
 }}
void rec(int i,int m){if(i==7){visit();return;}for(int v=m;v<=14;v++){a[i]=v;for(int p=0;p<(1<<i);p++)s[p+(1<<i)]=s[p]+v;rec(i+1,v);}}
int main(){for(int i=1;i<=250;i++)for(int j=1;j<=250;j++)if(i*j%251==1)invs[i]=j;for(int x=1;x<128;x++){pop[x]=__builtin_popcount((unsigned)x);int w[]={0,17,4,2,1};wt[x]=w[min(pop[x],8-pop[x])];}rec(0,-14);
assert(maxw[0]==90&&maxw[1]==153&&numg==1&&profiles.size()==10&&highcount[0]==2&&highcount[1]==3&&highcount[2]==4);vector<V>A(profiles.begin(),profiles.end());V D={8,16,56,44};int tested=0;
for(int i=0;i<10;i++)for(int j=i;j<10;j++)for(int k=j;k<10;k++)for(int l=k;l<10;l++){bool fits=1;for(int t=0;t<4;t++)if(A[i][t]+A[j][t]+A[k][t]+A[l][t]<D[t])fits=0;assert(!fits);tested++;}
cout<<"PASS / sorted seven prefixes "<<loops<<"; high candidates "<<candidates<<"; maximal high orbits incl cut "<<checked<<"; area>32 types "<<highcount[0]<<","<<highcount[1]<<","<<highcount[2]<<"; capacity odd/even "<<maxw[1]<<","<<maxw[0]<<"; four-bad eliminated "<<tested<<"\n";}
