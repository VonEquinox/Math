// Cold integer verifier. Regenerates forbiddens directly from the 5-edge graph. Works in the 7 physical coordinates with the last bit zero. For an arbitrary vanisher use any noncut-normalized replacement and score it after erasing the 15 diagonal vertices. No optimizer, no saved maxima or direction masks.
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <map>
#include <set>
#include <numeric>
using namespace std;using U=uint64_t;using V=array<int,8>;using E=array<int,2>;using B=array<U,2>;using W=array<int,132>;
void add(B&b,int s){b[s/64]|=U(1)<<(s%64);}bool touch(B a,B b){return (a[0]&b[0])||(a[1]&b[1]);}bool equal(int s,E e){return !((s>>e[0]^s>>e[1])&1);}
struct Price{int lut[16][256]{};W y;array<int,40>mx;int target;};
int val(Price const&w,B b){int k=0;for(int j=0;j<16;j++)k+=w.lut[j][(b[j>>3]>>(8*(j%8)))&255];return k;}
int main(int ac,char**av){assert(ac==5||ac==6);bool rank=ac==6;ifstream norms(av[1]),templates(av[2]),prices(av[3]);bool path=string(av[4])=="P";vector<E>G={{0,1},{2,3},{4,5},{0,2},{path?3:2,4}};set<B>F0; // rows of positive constraints
 for(int j=0;j<5;j++){E e=G[j];array<int,8>part{};int k=0;vector<int>rep;for(int u=0;u<8;u++)if(u!=e[0]&&u!=e[1])part[u]=k++,rep.push_back(u);part[e[0]]=part[e[1]]=6;rep.push_back(e[0]);bool fixed[7][7]{};for(int t=0;t<5;t++)if(t!=j){int a=part[G[t][0]],b=part[G[t][1]];assert(a!=b&&!fixed[a][b]);fixed[a][b]=fixed[b][a]=true;}
  for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){bool bad=fixed[a][b];for(int z=0;z<7;z++)bad=bad||(fixed[a][z]&&fixed[b][z]);if(!bad)continue;B h{};for(int s=1;s<128;s++)if(equal(s,e)&&equal(s,{rep[a],rep[b]}))add(h,s);F0.insert(h);}
  for(int t=0;t<j;t++){B h{};for(int s=1;s<128;s++)if(equal(s,e)&&equal(s,G[t]))add(h,s);F0.insert(h);}}
 vector<B>F(F0.begin(),F0.end());int expect=0;norms>>expect;assert(expect==1490);int nt;templates>>nt;assert(nt==180);vector<array<int,14>>T(nt);map<int,int>index;for(auto&r:T)for(auto &i:r){int v;templates>>v;if(!index.count(v)){int o=index.size();index[v]=o;}i=index[v];}
 const int keys=index.size(),hole=index.at(0);assert(keys<=40);int K;prices>>K;vector<Price>Q(K);W req{};for(int s=1;s<128;s++){req[s-1]=7;for(auto e:G)req[s-1]-=!equal(s,e);}for(int j=127;j<132;j++)req[j]=3;
 for(auto&w:Q){for(auto &u:w.y){prices>>u;assert(u>=0&&u<=4000000);}w.mx.fill(-1000000000);w.target=inner_product(w.y.begin(),w.y.end(),req.begin(),0);for(int j=0;j<16;j++)for(int m=1;m<256;m++){int s=8*j+__builtin_ctz(m);w.lut[j][m]=w.lut[j][m&(m-1)]+(s?w.y[s-1]:0);}}
 int cl[2][65536]{};for(auto const&[mask,id]:index){if(!mask)continue;bool edge=false;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){int h=0;for(int s=1;s<16;s++)if(!equal(s,{i,j}))h|=1<<s;edge|=h==mask;}cl[edge][mask]=id+1;}
 int lift[16]{};B diagonal{};for(int s=1;s<16;s++){int y=0;for(int j=0;j<3;j++)if(s>>j&1)y|=3<<(2*j);if(s&8)y|=1<<6;lift[s]=y;add(diagonal,y);}
 long long oris=0,ad=0;int slots[4]{};for(int j=0;j<expect;j++){int d;V a;norms>>d;for(int&i:a)norms>>i;assert(is_sorted(a.begin(),a.end())&&accumulate(a.begin(),a.end(),0)==2*d);
 do {oris++;int g[128]{};B b{};for(int s=1;s<128;s++){g[s]=g[s&(s-1)]+a[__builtin_ctz(s)];if(g[s]==d)add(b,s);}bool ok=true;for(B h:F)if(!touch(b,h)){ok=false;break;}if(!ok)continue;ad++;int sb=0;for(int s=1;s<16;s++)if(g[lift[s]]==d)sb|=1<<s;
 int nf=0,tr[5]={};for(int t=0;t<5;t++){auto e=G[t];int c1=(a[e[0]]+a[e[1]]==d),cz=(a[e[0]]+a[e[1]]==0);for(int v=0;v<8;v++)if(v!=e[0]&&v!=e[1]){c1+=(a[v]==d);cz+=(a[v]==0);}tr[t]=cz==5&&c1==2;if(t<3)nf+=tr[t];}assert(nf<=1);int id=cl[nf][sb]-1;B hh{b[0]&~diagonal[0],b[1]&~diagonal[1]};
 for(auto&w:Q){int sf=tr[3]*w.y[130]+tr[4]*w.y[131];int ve=val(w,hh)+sf;if(!rank||(!sb&&!nf))w.mx[hole]=max(w.mx[hole],ve);if(id>=0){int a0=val(w,b)+sf+tr[0]*w.y[127]+tr[1]*w.y[128]+tr[2]*w.y[129];w.mx[id]=max(w.mx[id],a0);}}
 }while(next_permutation(a.begin(),a.end()));}
 for(auto&w:Q)for(int j=0;j<keys;j++)assert(w.mx[j]>=0);if(rank){ofstream f(av[5]);for(auto &w:Q){f<<w.mx[hole];for(auto &t:T){int h=w.target;for(int id:t)if(id!=hole)h-=w.mx[id];f<<' '<<h;}f<<'\n';}}int least=100000000;for(auto &t:T){int best=-1000000000;for(auto&w:Q){int rhs=w.target;for(int id:t)rhs-=w.mx[id];best=max(best,rhs);}least=min(least,best);}
 cout<<(rank?"first-stage full-rank projected roles and true maximal vanisher ":"joint full-rank projected rows plus arbitrary virtual vanisher ")<<(path?"P6":"Y221")<<" | normalized orientations "<<oris<<" | individually allowed "<<ad<<" | forbidden "<<F.size()<<" | templates "<<nt<<" | integer prices "<<K<<" | minimum strict margin "<<least<<"\n";cout.flush();assert(least>0);}
