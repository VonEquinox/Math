// Independent exact DD replay: adjacency here comes from kernel DIMENSION of the common zero face, not counting prior rays.
// A, rows each 2+ and 2-. A zero-pattern face through r,s has exactly those two extreme rays iff they are adjacent.
#include <bits/stdc++.h>
using namespace std;using I=long long;using U=unsigned;using B=uint64_t;struct R{U s=0;array<int,32>x{};};
using U64=uint64_t;constexpr U64 MOD=1000000007;
int commonRank(vector<array<int,32>>&A,int h,U s){
 int ind[32],m=0;for(U v=s;v;v&=v-1)ind[m++]=__builtin_ctz(v);unsigned U0[32][32]{};int r=0;
 for(int i=0;i<h;i++){U64 z[32]{};for(int j=0;j<m;j++)z[j]=(MOD+A[i][ind[j]])%MOD;for(int j=0;j<m;j++){if(!z[j])continue;if(!U0[j][j]){for(int k=j;k<m;k++)U0[j][k]=z[k];r++;break;}U64 a=U0[j][j],b=z[j];for(int k=j+1;k<m;k++){U64 u=z[k]*a%MOD,v=b*U0[j][k]%MOD;z[k]=u>=v?u-v:u+MOD-v;}z[j]=0;}}
 return m-r;
}
int main(int argc,char**argv){ios::sync_with_stdio(false);cin.tie(nullptr);int n;while(cin>>n){vector<array<int,32>> A(n);for(auto&a:A)for(int&x:a)cin>>x;reverse(A.begin(),A.end());vector<R>L(32);for(int i=0;i<32;i++){L[i].s=1u<<i;L[i].x[i]=1;}int mx=32;long long pairs=0;
 // Greedy equality order minimizes the next positive/negative ray cross product. Choosing order does not change the final cone.
 for(int h=0;h<n;h++){int best=h,bp=INT_MAX;for(int t=h;t<n;t++){int p=0,m=0;for(auto&r:L){int v=0;for(int j=0;j<32;j++)v+=A[t][j]*r.x[j];p+=v>0;m+=v<0;}if(p*m<bp){bp=p*m;best=t;}}swap(A[h],A[best]);vector<int>P,Z,M,D;vector<R>N;for(int i=0;i<(int)L.size();i++){int v=0;for(int j=0;j<32;j++)v+=A[h][j]*L[i].x[j];D.push_back(v);if(v>0)P.push_back(i);else if(v<0)M.push_back(i);else{Z.push_back(i);N.push_back(L[i]);}}
  int words=(L.size()+63)/64;vector<vector<B>>bit(32,vector<B>(words,~0ULL));for(int i=0;i<(int)L.size();i++)for(U v=L[i].s;v;v&=v-1)bit[__builtin_ctz(v)][i>>6]&=~(1ULL<<(i&63));unordered_map<U,int>num;unordered_set<U>rays;for(auto &r:N)rays.insert(r.s);
  auto adjacent=[&](U u){return commonRank(A,h,u)==2;};
  for(int p:P)for(int m:M){pairs++;U u=L[p].s|L[m].s;if(rays.count(u))continue;auto it=num.find(u);bool ok=it==num.end()?adjacent(u):it->second!=0;if(it==num.end())num.emplace(u,ok);if(!ok)continue;R q;q.s=u;array<I,32>v{};I g=0;for(U t=u;t;t&=t-1){int j=__builtin_ctz(t);v[j]=I(D[p])*L[m].x[j]-I(D[m])*L[p].x[j];assert(v[j]>0);g=gcd(g,v[j]);}for(int i=0;i<32;i++){I x=v[i]/g;assert(x<=(1LL<<26));q.x[i]=int(x);}rays.insert(u);N.push_back(q);}
  L.swap(N);mx=max(mx,int(L.size()));if(argc>1&&string(argv[1])=="verbose")cerr<<"cut "<<h+1<<" rays "<<L.size()<<" pairs "<<bp<<"\n";
 }
 cout<<L.size()<<" "<<mx<<" "<<pairs<<" ";sort(L.begin(),L.end(),[](const R&a,const R&b){return a.s<b.s;});for(auto&r:L)cout<<r.s<<" ";cout<<"\n";if(argc>1&&string(argv[1])=="vectors")for(auto &r:L){cout<<r.s;for(int v:r.x)cout<<" "<<v;cout<<"\n";}}}
