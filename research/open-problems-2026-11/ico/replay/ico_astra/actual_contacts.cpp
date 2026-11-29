#include <bits/stdc++.h>
using namespace std;struct R{unsigned a,b;};int main(int argc,char**av){ios::sync_with_stdio(false);cin.tie(nullptr);ifstream in(av[1]);int n,m,nr,V;in>>n>>m>>nr>>V;int org[32][30],level[32][30],quot[9][9];long double val[9];for(int i=0;i<n;i++)for(int j=0;j<m;j++)in>>org[i][j]>>level[i][j];for(int i=0;i<V;i++)for(int j=0;j<V;j++)in>>quot[i][j];for(int j=0;j<V;j++)in>>val[j];int unit;in>>unit;
 vector<R>rr(nr);for(auto& z:rr)in>>z.a>>z.b;for(auto z:rr){vector<int>xs,ys;for(int i=0;i<n;i++)if(z.a>>i&1)xs.push_back(i);for(int j=0;j<m;j++)if(z.b>>j&1)ys.push_back(j);array<int,10>c={};for(auto i:xs)for(auto j:ys)c[org[i][j]]++;for(int side=0;side<2;side++){
 vector<int>&A=side?ys:xs;vector<int>&B=side?xs:ys;auto l=[&](int a,int b){return side?level[b][a]:level[a][b];};auto o=[&](int a,int b){return side?org[b][a]:org[a][b];};vector<int> kk=B;kk.push_back(-1);
 for(int p:kk){array<int,10>q=c;array<long double,10> mass={};int scale[32];for(auto a:A)scale[a]=p<0?unit:l(a,p);for(auto b:B){int best=10000;long double sq=0;for(auto a:A){int u=quot[l(a,b)][scale[a]];if(u<best){best=u;sq=val[l(a,b)]/val[scale[a]];}}for(auto a:A){if(quot[l(a,b)][scale[a]]==best)q[o(a,b)]++;mass[o(a,b)]+=sq*val[scale[a]]/val[l(a,b)];}}
 for(auto a:q)cout<<a<<' ';if(argc>2){for(auto a:mass)cout<<setprecision(12)<<(double)a<<' ';}cout<<'\n';}
 }} }
