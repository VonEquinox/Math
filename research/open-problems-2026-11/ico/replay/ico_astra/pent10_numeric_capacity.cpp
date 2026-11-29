// Safe per-cell gamma-face bound: if a gamma-face extreme ray contains i but not l, the ratio i/l is unbounded. Otherwise every true height satisfies u_i/u_l <= max_t t_i/t_l. Multiply by native target slack ratio and round UP on a common dyadic grid; outside a candidate support capacity is zero. Cross-column consistency is deliberately relaxed.
#include <iostream>
#include <cstdio>
#include <vector>
#include <cstdint>
#include <cassert>
#include <algorithm>
#include <utility>
#include <array>
using namespace std;const int Q=4096;int rt[32][32][30],lidx[32][30];struct Ray{unsigned m;array<int,32>a;};int main(int ac,char**av){assert(ac==3);FILE*fr=fopen(av[1],"r");assert(fr);for(int i=0;i<32;i++)for(int l=0;l<32;l++)for(int j=0;j<30;j++)fscanf(fr,"%d",rt[i][l]+j);fclose(fr);ios::sync_with_stdio(false);int ne;cin>>ne;fill(&lidx[0][0],&lidx[0][0]+32*30,-1);for(int t=0;t<ne;t++){int i,j;cin>>i>>j;lidx[i][j]=t;}int nr;cin>>nr;vector<Ray>a(nr);for(auto&t:a){cin>>t.m;for(int&x:t.a)cin>>x;}int ny;cin>>ny;FILE*out=fopen(av[2],"wb");assert(out);long long cut=0,total=0;for(int ff=0;ff<ny;ff++){unsigned r,c;cin>>r>>c;vector<uint16_t>coef(ne);vector<const Ray*>g;for(auto&t:a)if(!(t.m&~r))g.push_back(&t);assert(!g.empty());for(unsigned s=r;s;s&=s-1){int i=__builtin_ctz(s);unsigned common=r;for(auto*e:g)if(e->m>>i&1)common&=e->m;vector<array<int,3>>L;for(unsigned k=common&~(1u<<i);k;k&=k-1){int l=__builtin_ctz(k),x=0,y=1;for(auto*e:g)if(e->a[i]&&int64_t(e->a[i])*y>int64_t(x)*e->a[l])x=e->a[i],y=e->a[l];assert(x>0);L.push_back({l,x,y});}
 for(unsigned z=c;z;z&=z-1){int j=__builtin_ctz(z),co=Q,u=lidx[i][j];assert(u>=0);for(auto[l,x,y]:L){int64_t ceil=(int64_t(rt[i][l][j])*x+y-1)/y;assert(ceil>0);co=min<int64_t>(co,ceil);}coef[u]=co;cut+=co<Q;total++;}}
 assert(fwrite(coef.data(),sizeof(uint16_t),ne,out)==ne);}fclose(out);cout<<"PASS gamma-ray ratio/single-column capacities rows "<<ny<<" marked cells "<<ne<<" dyadic tightened incidences "<<cut<<" of "<<total<<" scale "<<Q<<"\n";}
