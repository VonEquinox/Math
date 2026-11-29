// All 1490 candidate true 7D unordered noncut normals/wedges after physical graph checks. No assumption of template symmetry; binary records 20 bytes. Calls program only on scratch output when needed.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cassert>
#include <vector>
#include <iostream>
#include <fstream>
using namespace std;using U=uint64_t;using V=array<int,8>;struct B{U a,b;};struct __attribute__((packed)) D{U lo,hi;uint16_t base;uint16_t flags;};static_assert(sizeof(D)==20);
int main(int ac,char**av){assert(ac==3);ifstream f(av[1]);ofstream o(av[2],ios::binary);int n,nf,x,y,z,t;f>>n>>nf>>x>>y>>z>>t;vector<B>F(nf);for(auto &h:F)f>>h.a>>h.b;vector<array<int,2>>G{{0,1},{2,3},{4,5},{x,y},{z,t}};vector<vector<int>>parts;for(int j=0;j<15;j++){vector<int>p{0,1,2,3,4,5,6,7};int u=0;for(int i=0;i<5;i++)for(int k=i+1;k<5;k++){if(j==5+u){int a=p[G[k][0]],b=p[G[k][1]];for(int&v:p)if(v==b)v=a;a=p[G[i][0]];b=p[G[i][1]];for(int&v:p)if(v==b)v=a;}u++;}if(j<5){int a=p[G[j][0]],b=p[G[j][1]];for(int&v:p)if(v==b)v=a;}parts.push_back(p);}
 long long nn=0;for(int j=0;j<n;j++){int sig,d;V a;f>>sig>>d;for(auto &v:a)f>>v;do{int g[128]{};B b{};for(int s=1;s<128;s++){g[s]=g[s&(s-1)]+a[__builtin_ctz(s)];if(g[s]==d){if(s<64)b.a|=1ULL<<s;else b.b|=1ULL<<(s-64);}}bool ok=true;for(auto h:F)if(!((h.a&b.a)||(h.b&b.b))){ok=false;break;}if(!ok)continue;int base=0;for(int s=1;s<16;s++){int m=(s&8)<<3;for(int k=0;k<3;k++)if(s>>k&1)m|=3<<(2*k);if(g[m]==d)base|=1<<s;}if(!base)continue;
 int fl=0;for(int j=0;j<15;j++){V p{};for(int i=0;i<8;i++)p[parts[j][i]]+=a[i];if(count(p.begin(),p.end(),d)==2&&count(p.begin(),p.end(),0)==6)fl|=1<<j;}D w{b.a,b.b,(uint16_t)base,(uint16_t)fl};o.write((char*)&w,sizeof(w));nn++;
 }while(next_permutation(a.begin(),a.end()));}cerr<<"7D/19 nonvanishing matching all orientations "<<nn<<endl;}
