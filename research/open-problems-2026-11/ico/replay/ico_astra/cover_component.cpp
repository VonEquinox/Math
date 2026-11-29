// Exact single-maximal-rectangle reconfiguration graph exploration in one full width-11 ordinary (NOT refined) cover component.
// If reached cap, results concern generated verified vertices only, not all components or even seed's entire component.
#include <bits/stdc++.h>
using namespace std;using u32=uint32_t;using u64=uint64_t;using R=array<u32,11>;const u32 M30=(1u<<30)-1;
int lb(u32 x){return __builtin_ctz(x);}struct Hash{size_t operator()(R const&r)const noexcept{size_t z=5619811;for(u32 v:r)z=(z^v)*0x9e3779b97f4a7c15ull;return z;}};
array<u32,32>Z;int E[32][30];vector<pair<int,int>>bad;u64 coll[840][14];
u32 rows(u32 b){u32 a=0;for(int i=0;i<32;i++)if(!(Z[i]&b))a|=u32(1)<<i;return a;}
u32 cols(u32 a){u32 b=M30;while(a){int i=lb(a);a&=a-1;b&=~Z[i];}return b;}
unordered_map<u64,vector<u32>> cache;
const vector<u32>&cands(u32 a,u32 b){u64 key=(u64(a)<<32)|b;auto it=cache.find(key);if(it!=cache.end())return it->second;u32 ac=rows(b),bc=cols(a);vector<u32>s{bc};unordered_set<u32> h{bc};while(ac){int i=lb(ac);ac&=ac-1;int n=s.size();for(int j=0;j<n;j++){u32 u=s[j]&~Z[i];if(h.insert(u).second)s.push_back(u);}}return cache.emplace(key,s).first->second;}
int main(int argc,char**argv){ifstream f(argv[1]),ff(argv[2]);for(auto &x:Z)f>>x;int n,np,ns;f>>n>>np>>ns;for(int e=0;e<n;e++){int i,j;f>>i>>j;E[i][j]=e;}for(int q=0;q<np;q++){int x,y;f>>x>>y;coll[x][y/64]|=1ull<<(y%64);coll[y][x/64]|=1ull<<(x%64);}R r;int u,v;ff>>u>>v;assert(u==0);u32 a;for(auto&b:r){ff>>a>>b;assert(rows(b)==a&&cols(a)==b);}sort(r.begin(),r.end());int cap=atoi(argv[4]);
unordered_map<R,int,Hash>dist;dist[r]=0;vector<R>queue{r};int visited=0,least=INT_MAX,depth=0;long long arcs=0;
while(visited<int(queue.size())&&int(queue.size())<cap){r=queue[visited++];int d=dist[r];depth=max(d,depth);u32 ra[11]={},rb[11]={};u64 pp[11][14]={};int tot=0;
 for(int i=0;i<32;i++){u32 once=0,more=0;for(u32 b:r)if(!(Z[i]&b)){more|=once&b;once|=b;}assert((once | Z[i])==M30);once&=~more;
  for(int l=0;l<11;l++)if(!(Z[i]&r[l])){u32 w=once&r[l];if(w){ra[l]|=1u<<i;rb[l]|=w;}while(w){int j=lb(w);w&=w-1;int e=E[i][j];for(int q=0;q<14;q++)tot+=__builtin_popcountll(pp[l][q]&coll[e][q]);pp[l][e/64]|=1ull<<(e%64);}}
 }
 if(tot<least){least=tot;cout<<"best refined failures "<<tot<<" visited "<<visited<<" depth "<<d<<endl;ofstream o(argv[3]);o<<0<<" "<<tot<<endl;for(u32 b:r)o<<rows(b)<<" "<<b<<endl;}
 for(int l=0;l<11;l++){assert(ra[l]&&rb[l]);const auto& s=cands(ra[l],rb[l]);for(u32 b:s)if(b!=r[l]){++arcs;R q=r;q[l]=b;sort(q.begin(),q.end());if(dist.emplace(q,d+1).second)queue.push_back(q);}}
 if(visited%10000==0)cout<<"checkpoint "<<visited<<" queued "<<queue.size()<<" depth "<<d<<" min "<<least<<" branches "<<arcs<<endl;
}
cout<<"done "<<visited<<" queued "<<queue.size()<<" exhaust "<<(visited==(int)queue.size())<<" depth "<<depth<<" min "<<least<<" arcs "<<arcs<<endl;
}
