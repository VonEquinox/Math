// For the *one* missing 4D row, allow every maximal ordinary noncut replacement, regardless of its 4D shadow. Delete all its diagonal points again. This orbit-dominating relaxation preserves all original hits of a vanisher. No multi-generation data required.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cassert>
#include <climits>
#include <iostream>
#include <fstream>
#include <vector>
using namespace std;using U=uint64_t;using V=array<int,8>;struct B{U a,b;};struct Price{array<array<int,256>,16>s{};int off[2];int mx=-1,gamma=-1,of=0; vector<pair<int,int>> top;V a;int d=0,sig=0;B mask{};};
int trigger(V const&a,int d,int i,int j){int z=(a[i]+a[j]==0),u=(a[i]+a[j]==d);for(int v=0;v<8;v++)if(v!=i&&v!=j){z+=a[v]==0;u+=a[v]==d;}return z==5&&u==2;}
int main(int ac,char**av){assert(ac==4);ifstream f(av[1]),r(av[2]);ofstream o(av[3]);int n,nf,x,y,z,t,K;f>>n>>nf>>x>>y>>z>>t;vector<B>F(nf);for(auto&v:F)f>>v.a>>v.b;r>>K;vector<Price>Y(K);B diag{};for(int m=0;m<128;m++)if(!((m^(m>>1))&21)){if(m<64)diag.a|=1ULL<<m;else diag.b|=1ULL<<(m-64);}
 B coset[128]{}; B gs[128]{}; for(int g=1;g<128;g++)for(int s=1;s<128;s++)if(!__builtin_parity(s&g)){if(s<64)coset[g].a|=1ULL<<s;else coset[g].b|=1ULL<<(s-64);if(g<64)gs[s].a|=1ULL<<g;else gs[s].b|=1ULL<<(g-64);}long long heavy=0,scalar=0; for(auto&p:Y){int w[132];r>>p.mx;for(int &v:w)r>>v;for(int s=1;s<128;s++)if(w[s-1])p.top.push_back({w[s-1],s});sort(p.top.rbegin(),p.top.rend());for(int i=0;i<16;i++)for(int m=1;m<256;m++){int j=8*i+__builtin_ctz(m);p.s[i][m]=p.s[i][m&(m-1)]+(j?w[j-1]:0);}p.off[0]=w[130];p.off[1]=w[131];} long long nn=0;
 for(int j=0;j<n;j++){V a;int sig,d;f>>sig>>d;for(auto &v:a)f>>v;do{int g[128]{};B b{};for(int m=1;m<128;m++){g[m]=g[m&(m-1)]+a[__builtin_ctz(m)];if(g[m]==d){if(m<64)b.a|=1ULL<<m;else b.b|=1ULL<<(m-64);}}
 bool good=true;for(auto q:F)if(!(q.a&b.a)&&!(q.b&b.b)){good=false;break;}if(!good)continue;nn++;B orig=b;b.a&=~diag.a;b.b&=~diag.b;uint8_t M[16];for(int i=0;i<8;i++){M[i]=(b.a>>(8*i))&255;M[8+i]=(b.b>>(8*i))&255;}int o0=trigger(a,d,x,y),o1=trigger(a,d,z,t); auto masked=[&](Price const&p,B h){int v=0;for(int i=0;i<8;i++)v+=p.s[i][(h.a>>(8*i))&255]+p.s[8+i][(h.b>>(8*i))&255];return v;};
 for(auto&p:Y){int sc=0;for(int i=0;i<16;i++)sc+=p.s[i][M[i]];
 if(sc+p.off[0]*o0+p.off[1]*o1<=p.mx)continue;
 auto setmax=[&](int v,int gamma,int off,B h){if(v>p.mx)p.mx=v,p.mask=h,p.a=a,p.d=d,p.sig=sig,p.gamma=gamma,p.of=off;};
 for(int h=0;h<2;h++)if(h?o1:o0){int u=h?z:x,v=h?t:y;int vmask=(1<<u)^(1<<v);if(vmask&128)vmask^=128;auto f=coset[vmask];if(!((orig.a&diag.a&f.a)||(orig.b&diag.b&f.b))){B hh={b.a&f.a,b.b&f.b};setmax(masked(p,hh)+p.off[h],vmask,1<<h,hh);}}
 if(sc<=p.mx)continue;heavy++;B eligible{~1ULL,~0ULL};for(auto [wt,s]:p.top){if(wt<=sc-p.mx-1)break;if((s<64?b.a>>s:b.b>>(s-64))&1){eligible.a&=gs[s].a;eligible.b&=gs[s].b;if(!(eligible.a|eligible.b))break;}}
 for(unsigned part=0;part<2;part++)for(U rem=part?eligible.b:eligible.a;rem;rem&=rem-1){int g=part*64+__builtin_ctzll(rem);auto f=coset[g];B h{b.a&f.a,b.b&f.b};scalar++;setmax(masked(p,h),g,0,h);}}
 }while(next_permutation(a.begin(),a.end()));}for(auto&p:Y){o<<p.mx<<' '<<p.sig<<' '<<p.d;for(auto v:p.a)o<<' '<<v;o<<' '<<p.mask.a<<' '<<p.mask.b<<' '<<p.gamma<<' '<<p.of<<'\n';}cerr<<"all raw maximal sources permitted for virtual vanisher: "<<nn<<" x "<<K<<" heavy raw "<<heavy<<" subcoset evaluations "<<scalar<<" exact prices\n";}
