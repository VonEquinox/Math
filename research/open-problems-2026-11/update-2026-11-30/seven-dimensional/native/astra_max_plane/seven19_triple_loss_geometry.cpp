// Independently enumerate the possible 7D noncut sheets for an extra vanisher on the 3x2 matching (01)(23)(45); (6),(7) single. File input is the verified unordered 7D Cramer normals of all profiles, plus explicit positive-hitting masks. Raw masks use bit s (not s-1).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <numeric>
using namespace std;using U=uint64_t;using V=array<int,8>;using S=array<int,5>;
struct B{U a,b;};struct D{U a,b;int32_t sig,base,trig,off;int16_t v[9];int16_t pad[3];};static_assert(sizeof(D)==56);
int trigger(V const&a,int d,int i,int j){int z=(a[i]+a[j]==0),u=(a[i]+a[j]==d);for(int v=0;v<8;v++)if(v!=i&&v!=j){z+=a[v]==0;u+=a[v]==d;}return z==5&&u==2;}
int main(int ac,char**av){assert(ac==3);ifstream f(av[1]);ofstream o(av[2],ios::binary);int n,nf,x,y,z,t;f>>n>>nf>>x>>y>>z>>t;vector<B>F(nf);for(auto&v:F)f>>v.a>>v.b;int viable[4]={},cnt=0,ori=0;long long probed=0;
 for(int j=0;j<n;j++){V a;int sig,d;f>>sig>>d;for(auto &v:a)f>>v;do{probed++;int k=0,h=-1;for(int p=0;p<3;p++)if(trigger(a,d,2*p,2*p+1)){k++;h=p;}assert(k<=1);S s={a[0]+a[1],a[2]+a[3],a[4]+a[5],a[6],a[7]};int C=0,eq=0,ze=0,nn=0,pp=0;for(auto u:s)eq+=u==d,ze+=u==0,nn+=u==-d,pp+=u==-2*d;
 if(eq==2&&ze==3){if(k!=1)continue;C=1;}else if(eq==3&&ze==1&&nn==1){if(k)continue;C=2;}else if(eq==4&&pp==1){if(k)continue;C=3;}else if(k)continue;
 int sb=0;for(int m=1;m<16;m++){int v=0;for(int i=0;i<4;i++)if(m>>i&1)v+=s[i];if(v==d)sb|=1<<m;}if(!C&&sb)continue;
 int g[128]{};B b{};for(int m=1;m<128;m++){g[m]=g[m&(m-1)]+a[__builtin_ctz(m)];if(g[m]==d){if(m<64)b.a|=1ULL<<m;else b.b|=1ULL<<(m-64);}}
 bool good=true;for(auto q:F)if(!(q.a&b.a)&&!(q.b&b.b)){good=false;break;}if(!good)continue;viable[C]++;int off=trigger(a,d,x,y)+2*trigger(a,d,z,t);D w{};w.a=b.a;w.b=b.b;w.sig=sig;w.base=sb;w.trig=h;w.off=off;w.v[0]=d;for(int i=0;i<8;i++)w.v[1+i]=a[i];o.write((char*)&w,sizeof(w));}while(next_permutation(a.begin(),a.end()));}
 cerr<<"orientations "<<probed<<" retained empty/cut/A/P:";for(int i:viable)cerr<<' '<<i;cerr<<endl;}
