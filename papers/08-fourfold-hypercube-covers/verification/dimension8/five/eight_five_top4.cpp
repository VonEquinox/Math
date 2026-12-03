// Colored layer profiles relative to a common mod-2 support of four saturated d=2 rows.
#include <bits/stdc++.h>
#include <cassert>
using namespace std;using V=array<uint8_t,15>;int main(int ac,char**av){ifstream f(av[1]);int d,a[9],h[4],wt;int pc[512],off[5]={0,0,2,5,9};for(int x=0;x<512;x++)pc[x]=__builtin_popcount((unsigned)x);set<V> pv[10][3];
while(f>>d){for(int&i:a)f>>i;for(int&i:h)f>>i;f>>wt;int z[512]={},par=0;for(int i=0;i<9;i++)if(a[i]&1)par|=1<<i;vector<int>H;for(int x=1;x<512;x++){z[x]=z[x^(x&-x)]+a[__builtin_ctz((unsigned)x)];if(pc[x]<=4&&z[x]==d)H.push_back(x);}
for(int p=1;p<512;p++)if(pc[p]==4||pc[p]==6||pc[p]==8){V h{};for(int x:H)h[off[pc[x]]+pc[x&p]]++;if(d==1&&wt>=768)pv[pc[p]][0].insert(h);if(d==4)pv[pc[p]][2].insert(h);if(d==2&&par==p&&wt>=420)pv[pc[p]][1].insert(h);}}
for(int s:{4,6,8})for(int g=0;g<3;g++){auto&E=pv[s][g];vector<V>z(E.begin(),E.end()),pr;sort(z.begin(),z.end(),[](auto&a,auto&b){return accumulate(a.begin(),a.end(),0)>accumulate(b.begin(),b.end(),0);});for(auto&p:z){bool dom=0;for(auto&q:pr){bool all=1;for(int j=0;j<14;j++)if(q[j]<p[j]){all=0;break;}if(all){dom=1;break;}}if(!dom)pr.push_back(p);}for(auto&p:pr){cout<<s<<' '<<g;for(int j=0;j<14;j++)cout<<' '<<(int)p[j];cout<<"\n";}cerr<<s<<","<<g<<": "<<E.size()<<" -> "<<pr.size()<<"\n";}}
