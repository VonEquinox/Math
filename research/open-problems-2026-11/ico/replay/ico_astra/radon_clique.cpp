/* Deterministic complete Tomita greedy-color branch and bound; H3 reps optional as first vertex.
 * Unrestricted degree ordering within each neighbor graph. Check all root orbits and output exact clique size+example. */
#include <bits/stdc++.h>
using namespace std;const int W=14,M=896;
struct BB{array<uint64_t,W>a{}; inline void set(int i){a[i>>6]|=1ULL<<(i&63);}inline void rem(int i){a[i>>6]&=~(1ULL<<(i&63));}inline int pop(){int n=0;for(auto x:a)n+=__builtin_popcountll(x);return n;} inline int first(int j=0)const{for(;j<W;j++)if(a[j])return (j<<6)+__builtin_ctzll(a[j]);return -1;}};
BB operator&(const BB&x,const BB&y){BB z;for(int i=0;i<W;i++)z.a[i]=x.a[i]&y.a[i];return z;}
BB V[M];vector<int>mp,best,cur;long long nd=0;
void dfs(BB avail){nd++;if(cur.size()>best.size()){best.clear();for(int v:cur)best.push_back(mp[v]);}
 int list[M],cl[M],k=0,nc=0,rv;BB rem=avail;while(rem.first()>=0){nc++;BB h=rem;int p=0;while((rv=h.first(p))>=0){list[k]=rv;cl[k++]=nc;h.rem(rv);rem.rem(rv);p=rv>>6;for(int q=p;q<W;q++)h.a[q]&=~V[rv].a[q];}}
 for(int i=k-1;i>=0;i--){if(cur.size()+cl[i]<=best.size())break;int v=list[i];cur.push_back(v);dfs(avail&V[v]);cur.pop_back();avail.rem(v);}
}
int main(int argc,char**argv){int n,nr;cin>>n>>nr;vector<int>rep(nr);for(auto &v:rep)cin>>v;vector<pair<int,int>>cell(n);vector<BB>adj(n);
 for(int i=0;i<n;i++){int k;cin>>cell[i].first>>cell[i].second>>k;while(k--){int u;cin>>u;adj[i].set(u);adj[u].set(i);}}
 if(argc>1){rep.resize(n);iota(rep.begin(),rep.end(),0);}
 for(int root:rep){auto H=adj[root];mp.clear();for(int b=H.first();b>=0;b=H.first()){mp.push_back(b);H.rem(b);}sort(mp.begin(),mp.end(),[&](int x,int y){int a=(adj[x]&adj[root]).pop(),b=(adj[y]&adj[root]).pop();return a==b?x<y:a>b;});int m=mp.size();mp.push_back(root);BB avail;for(int i=0;i<m;i++){avail.set(i);V[i]=BB{};for(int j=0;j<m;j++)if(adj[mp[i]].a[mp[j]>>6]>>(mp[j]&63)&1)V[i].set(j);}cur={m};long long old=nd;dfs(avail);cout<<"root "<<root<<" deg "<<m<<" nodes "<<nd-old<<" cumulative lower "<<best.size()<<"\n";}
 cout<<"maximum "<<best.size()<<" nodes "<<nd<<" Q-coordinates (facet,vertex)";for(int i:best)cout<<" ("<<cell[i].first<<","<<cell[i].second<<")";cout<<endl;
}
