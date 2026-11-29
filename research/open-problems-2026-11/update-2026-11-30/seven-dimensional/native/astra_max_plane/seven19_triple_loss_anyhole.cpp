// For the *one* missing 4D row, allow every maximal ordinary noncut replacement, regardless of its 4D shadow. Delete all its diagonal points again. This orbit-dominating relaxation preserves all original hits of a vanisher. No multi-generation data required.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cassert>
#include <climits>
#include <iostream>
#include <fstream>
#include <vector>
using namespace std;using U=uint64_t;using V=array<int,8>;struct B{U a,b;};struct Price{array<array<int,256>,16>s{};int off[2];int mx=-1;V a;int d=0,sig=0;B mask{};};
int trigger(V const&a,int d,int i,int j){int z=(a[i]+a[j]==0),u=(a[i]+a[j]==d);for(int v=0;v<8;v++)if(v!=i&&v!=j){z+=a[v]==0;u+=a[v]==d;}return z==5&&u==2;}
int main(int ac,char**av){assert(ac==4);ifstream f(av[1]),r(av[2]);ofstream o(av[3]);int n,nf,x,y,z,t,K;f>>n>>nf>>x>>y>>z>>t;vector<B>F(nf);for(auto&v:F)f>>v.a>>v.b;r>>K;vector<Price>Y(K);B diag{};for(int m=0;m<128;m++)if(!((m^(m>>1))&21)){if(m<64)diag.a|=1ULL<<m;else diag.b|=1ULL<<(m-64);}
 for(auto&p:Y){int w[132];for(int &v:w)r>>v;for(int i=0;i<16;i++)for(int m=1;m<256;m++){int j=8*i+__builtin_ctz(m);p.s[i][m]=p.s[i][m&(m-1)]+(j?w[j-1]:0);}p.off[0]=w[130];p.off[1]=w[131];} long long nn=0;
 for(int j=0;j<n;j++){V a;int sig,d;f>>sig>>d;for(auto &v:a)f>>v;do{int g[128]{};B b{};for(int m=1;m<128;m++){g[m]=g[m&(m-1)]+a[__builtin_ctz(m)];if(g[m]==d){if(m<64)b.a|=1ULL<<m;else b.b|=1ULL<<(m-64);}}
 bool good=true;for(auto q:F)if(!(q.a&b.a)&&!(q.b&b.b)){good=false;break;}if(!good)continue;nn++;b.a&=~diag.a;b.b&=~diag.b;uint8_t M[16];for(int i=0;i<8;i++){M[i]=(b.a>>(8*i))&255;M[8+i]=(b.b>>(8*i))&255;}int o0=trigger(a,d,x,y),o1=trigger(a,d,z,t);
 for(auto&p:Y){int val=p.off[0]*o0+p.off[1]*o1;for(int i=0;i<16;i++)val+=p.s[i][M[i]];if(val>p.mx)p.mx=val,p.mask=b,p.a=a,p.d=d,p.sig=sig;}
 }while(next_permutation(a.begin(),a.end()));}for(auto&p:Y){o<<p.mx<<' '<<p.sig<<' '<<p.d;for(auto v:p.a)o<<' '<<v;o<<' '<<p.mask.a<<' '<<p.mask.b<<'\n';}cerr<<"all raw maximal sources permitted for virtual vanisher: "<<nn<<" x "<<K<<" exact prices\n";}
