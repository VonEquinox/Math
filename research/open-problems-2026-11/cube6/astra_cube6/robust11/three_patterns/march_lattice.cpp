#include <bits/stdc++.h>
using namespace std;struct Move{vector<pair<int,int>> d;};static unsigned long long rng=128707;unsigned nex(){rng^=rng<<7;rng^=rng>>9;return rng;}
int main(int argc,char**argv){if(argc<4)return 2;ifstream f(argv[1]),g(argv[2]);ofstream ans(argv[3]);int n,m;f>>n>>m;vector<Move>D;vector<vector<int>>up(n);
 for(int j=0;j<m;j++){int l;f>>l;Move a,b;for(int t=0;t<l;t++){int i,z;f>>i>>z;a.d.push_back({i,z});b.d.push_back({i,-z});}for(auto v:{a,b}){int q=D.size();for(auto [i,z]:v.d)if(z>0)up[i].push_back(q);D.push_back(v);}}
 auto neg=[](int v){return v<0?v*v:0;};int k,l;int seed=0,global=INT_MAX;while(g>>k>>l){vector<int>E(l),start(n),v(n),best(n);for(int&x:E)g>>x;for(int&x:start)g>>x;int bv=0;for(int x:start)bv+=neg(x);best=start;v=start;int cost=bv;int steps=seed<24?100000:18000;
 for(int it=0;it<=steps;it++){
  if(cost<global){global=cost;cerr<<"best "<<k<<" "<<cost<<" at "<<seed<<" "<<it<<endl;}
  if(!cost){ans<<k<<" "<<l;for(int x:E)ans<<" "<<x;for(int x:v)ans<<" "<<x;ans<<endl;return 0;}
  if(cost<bv){bv=cost;best=v;}if(it%2048==2047){v=best;cost=bv;}
  int i=nex()%n;if(it%5)while(v[i]>=0)i=(i+1)%n;
  int cm=0,bd=999;int tries=it%5?12:1;
  for(int u=0;u<tries;u++){int j=it%5?up[i][nex()%up[i].size()]:nex()%D.size();int d=0;for(auto [h,t]:D[j].d)d+=neg(v[h]+t)-neg(v[h]);if(d<bd){bd=d;cm=j;}if(d<0)break;}
  if(bd<=0||(bd<=2&&(nex()%100<((it%2048)<500?13:2)))){for(auto [h,t]:D[cm].d)v[h]+=t;cost+=bd;}
 }seed++;}cerr<<"NO found in heuristics (not infeasibility) "<<seed<<" "<<global<<endl;}
