// Second, direct exact necessary-condition verifier for k=22 low Walsh columns.
// Computes every Walsh column from the 63 bipartitions; at end simply tests whether
// low types 2111 and 11111 could give the required degree-two coefficients mod 4.
// No 41 switching, high construction, numerical ILP, or quartic orientation enumerator here.
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using A35=array<int,35>;using A21=array<int,21>;using B7=array<int,7>;using u32=uint32_t;using ll=long long;
struct col{A35 d4;A21 d2;vector<pair<int,int>> sparse;};
vector<int> tri,edge;vector<col> y,c211;col cc[7];vector<int> centres[35];ll nodes=0,leaves=0,mod2pass=0,mod4pass=0;long long denom=0;
int pop(int x){return __builtin_popcount(unsigned(x));}
void masks(int j,int l,int m,vector<int>&z){if(!l){z.push_back(m);return;}for(int a=j;a<7;a++)masks(a+1,l-1,m|(1<<a),z);}
void gen(B7 b,int i,int rem){
 if(i<6){for(int v=0;v<=rem;v++){b[i]=v;gen(b,i+1,rem-v);}return;}b[6]=rem;
 B7 f=b;sort(f.begin(),f.end());if(f!=B7{0,0,0,0,1,1,3}&&f!=B7{0,0,0,1,1,1,2}&&f!=B7{0,0,1,1,1,1,1})return;
 col c{};for(int s=1;s<128;s++){if(pop(s)>3)continue;int h=0;for(int v=0;v<7;v++)if(s>>v&1)h+=b[v];if(h!=pop(s)-1)continue;
 for(int j=0;j<35;j++)c.d4[j]+=pop(s&(127^tri[j]))%2?1:-1;for(int e=0;e<21;e++)c.d2[e]+=pop(s&edge[e])%2?1:-1;}
 for(int j=0;j<35;j++){assert(c.d4[j]%8==0);c.d4[j]/=8;assert(c.d4[j]>=0);if(c.d4[j])c.sparse.push_back({j,c.d4[j]});}
 for(int j=0;j<21;j++){assert(c.d2[j]%8==0);c.d2[j]/=8;}
 if(f[6]==3){assert(c.sparse.size()==5);y.push_back(c);}
 else if(f[6]==2){assert(c.sparse.size()==1&&c.sparse[0].second==3);centres[c.sparse[0].first].push_back(c211.size());c211.push_back(c);}
 else{assert(c.sparse.empty());for(int v:c.d2)assert(v%4==0);}
}
struct gf2{u32 b[21]{};void add(u32 v){while(v){int i=__builtin_ctz(v);if(!b[i]){b[i]=v;return;}v^=b[i];}}bool has(u32 v){while(v){int i=__builtin_ctz(v);if(!b[i])return false;v^=b[i];}return true;}};
void finaltest(const A35&d,const A21&v2){
 ++leaves;A21 r=v2;gf2 git;
 for(int i=0;i<35;i++){assert(d[i]>=0&&d[i]%3==0);if(!d[i])continue;
  auto &rep=c211[centres[i][0]];for(int e=0;e<21;e++)r[e]-=d[i]/3*rep.d2[e];
  for(auto j:centres[i]){u32 dv=0;for(int e=0;e<21;e++){int z=c211[j].d2[e]-rep.d2[e];assert(z%2==0);if((z/2)%2)dv|=1u<<e;}git.add(dv);}
 }
 u32 target=0;for(int e=0;e<21;e++){if(r[e]%2)return;if((r[e]/2)%2)target|=1u<<e;}
 ++mod2pass;if(git.has(target))++mod4pass;
}
void dfs(const vector<int>&cand,A35 d,A21 e2);
void row_branches(const vector<int>& opts,int k,const vector<int>&left,int row,A35&d,A21&e2){
 if(k==(int)opts.size()){if(d[row]%3==0)dfs(left,d,e2);return;}
 int b=opts[k];auto &c=y[b];int ub=100;for(auto[j,v]:c.sparse)ub=min(ub,d[j]/v);
 for(int t=0;t<=ub;t++){
  row_branches(opts,k+1,left,row,d,e2);
  if(t<ub){for(auto[j,v]:c.sparse)d[j]-=v;for(int e=0;e<21;e++)e2[e]-=c.d2[e];}
 }
 for(auto[j,v]:c.sparse)d[j]+=ub*v;for(int e=0;e<21;e++)e2[e]+=ub*c.d2[e];
}
void dfs(const vector<int>&cand,A35 d,A21 e2){
 ++nodes;vector<int> keep;vector<int> rowopts[35];for(int b:cand){bool ok=true;for(auto[j,v]:y[b].sparse)if(d[j]<v)ok=false;if(!ok)continue;keep.push_back(b);for(auto[j,v]:y[b].sparse)rowopts[j].push_back(b);}
 int best=-1,score=99999;for(int j=0;j<35;j++){if(rowopts[j].empty()){if(d[j]%3)return;continue;}
  int z=10*(int)rowopts[j].size()+d[j];if(z<score){best=j;score=z;}}
 if(best<0){finaltest(d,e2);return;}
 vector<int> left;for(int b:keep)if(!y[b].d4[best])left.push_back(b);
 row_branches(rowopts[best],0,left,best,d,e2);
}
int main(int ac,char**av){
 if(ac!=2)return 1;masks(0,3,0,tri);masks(0,2,0,edge);gen({},0,5);assert(y.size()==105&&c211.size()==140);for(auto&q:centres)assert(q.size()==4);
 vector<int> all(y.size());iota(all.begin(),all.end(),0);ifstream f(av[1]);int p,j,x=0;while(f>>p>>j){A35 d;A21 v;for(int&z:d)f>>z;for(int&z:v)f>>z;assert(f);dfs(all,d,v);x++;}
 cout<<"instances="<<x<<" recursion_nodes="<<nodes<<" complete_fourth_Walsh_allocations="<<leaves<<" pass_second_Walsh_mod2="<<mod2pass<<" pass_second_Walsh_mod4="<<mod4pass<<'\n';
}
