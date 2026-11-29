// Orthant subdivision of parameter space makes every real cone pointed.
// Counting canonical endpoints cannot increase in specialization: evaluate
// every vertex-ray of the refined normal-fan arrangement to recover the
// entire UPWARD-CLOSED Pareto spectrum; never claim all attained exact pairs.
#define main inherited_geometry
#include "polar_fourlevel_real.cpp"
#undef main
using U=unsigned;using NS=vector<vector<R>>;
map<pair<int,int>,int>G;
void visit(V p, NS&all,vector<U>&st){const int n=all.size();set<U>sets[2];for(int j=0;j<n;j++){Q b[2];U m[2]={};bool first=true;for(auto&r:all[j]){Q t=dot(p,r.v);for(int k=0;k<2;k++){int v=first?-1:sg(t-b[k])*(k?-1:1);if(v<0)b[k]=t,m[k]=r.m;else if(!v)m[k]|=r.m;}first=false;}for(int k=0;k<2;k++){U a=st[j]|m[k],id=0;for(int i=0;i<n;i++)if(!(st[i]&~a))id|=1u<<i;assert(id&(1u<<j));sets[k].insert(id);}}
 for(int k=0;k<2;k++){U seen=0;for(auto m:sets[k]){assert(!(seen&m));seen|=m;}assert(__builtin_popcount(seen)==n);}int x=sets[0].size(),y=sets[1].size();if(x>y)swap(x,y);G[{x,y}]++;}
int main(){int cases;cin>>cases;for(int cc=0;cc<cases;cc++){int n;cin>>n;NS all(n);vector<U>st(n);set<V>walls;for(int a=0;a<3;a++){V e=zero;e[a]={1,0};walls.insert(e);}for(int j=0;j<n;j++){int m;cin>>st[j]>>m;auto& A=all[j];A.resize(m);for(auto&r:A){cin>>r.m;for(auto&z:r.v)cin>>z.a>>z.b;}
 // Sorted/floating convex hulls are not needed. A hull edge belongs to a
 // supporting plane through some three affinely independent data points.
 // Keeping all differences in such a plane is a safe over-refinement.
 vector<vector<int>>inc(m,vector<int>(m));bool nd=false;for(int i=0;i<m;i++)for(int k=0;k<i;k++)for(int l=0;l<k;l++){V u=cross(A[i].v-A[k].v,A[i].v-A[l].v);if(u==zero)continue;int a=0,b=0;vector<int> face;const Q targ=dot(A[i].v,u);for(int z=0;z<m;z++){int d=sg(dot(A[z].v,u)-targ);a=min(a,d);b=max(b,d);if(!d)face.push_back(z);if(a<0&&b>0)break;}if(a||b)nd=true;if(a>=0||b<=0)for(int x:face)for(int y:face)inc[x][y]=1;}
 for(int i=0;i<m;i++)for(int l=0;l<i;l++)if(!nd||inc[i][l])walls.insert(norm(A[i].v-A[l].v));}
 assert(!walls.count(zero));vector<V>W(walls.begin(),walls.end());set<V>S;for(int i=0;i<W.size();i++)for(int l=0;l<i;l++){V z=cross(W[i],W[l]);assert(z!=zero);S.insert(z);}map<pair<int,int>,int>old=G;for(auto z:S)visit(z,all,st);cout<<"PLANE "<<cc<<" wall "<<W.size()<<" rays "<<S.size()<<" small";for(auto [v,x]:G)if(v.first<=8&&x>old[v])cout<<" "<<v.first<<","<<v.second;cout<<endl;}
 cout<<"PASS true upper-closed shore Pareto on all projective planes by lower-semicontinuous endpoint equality, candidate pairs";for(auto [v,x]:G)if(v.first<=10)cout<<" "<<v.first<<","<<v.second<<"*"<<x;cout<<endl;}
