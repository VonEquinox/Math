#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <unordered_set>
#include <vector>
using namespace std;using U=uint64_t;constexpr int prime=257;int inv_[prime];
static int bc(int n,int k){int z=1;for(int i=1;i<=k;++i)z=z*(n-i+1)/i;return z;}
static int mod(int x){x%=prime;return x<0?x+prime:x;}
static void run(int n){const int d=n+1,L=1<<n;int C[64][7]={},w[64]={},Q=1;
 for(int s=1;s<=n;s++)Q=lcm(Q,s*bc(n,s));
 for(int x=0;x<L;x++){C[x][0]=1;for(int j=0;j<n;j++)C[x][j+1]=x>>j&1;if(x){int s=__builtin_popcount(unsigned(x));w[x]=Q/(s*bc(n,s));}}
 unordered_set<U> cur{0},next;long long total=0,eq=0,ant=0,nontriv=0; array<int,7>best{},MAXA{};U levels[7]={},upper[64]={}; for(int x=1;x<L;x++){levels[__builtin_popcount(unsigned(x))]|=U(1)<<x;for(int y=1;y<L;y++)if(x!=y&&(x&y)==x)upper[x]|=U(1)<<y;}array<long long,7>seen{},equal{};
 
 int DD[7]={}, K[7]={}; vector<vector<int>> coins(n+1),out(n+1);vector<vector<bool>> can(n+1); vector<unordered_set<int>> bad(n+1);
 for(int j=1;j<=n;j++){int L=1;for(int a=j;a<=n;a++)L=lcm(L,a);DD[j]=L/j;K[j]=L;for(int a=j;a<=n;a++)coins[j].push_back(L/(a*bc(n,a)));can[j].assign(DD[j]+1,false);can[j][0]=true;for(int v=1;v<=DD[j];v++)for(int c:coins[j])if(v>=c && can[j][v-c])can[j][v]=true;}
 for(int r=0;r<=n;r++){
  if(r)cout<<" n="<<n<<" affine dimension="<<r-1<<" #traces="<<cur.size()<<'\n'<<flush;
  for(U F:cur){
    if(r){int s=n,mass=0;for(U a=F;a;a&=a-1){int x=__builtin_ctzll(a);s=min(s,__builtin_popcount(unsigned(x)));mass+=w[x];}if(s*mass>Q){cerr<<"counter n="<<n<<" mask="<<F<<" min="<<s<<" mass="<<mass<<"/"<<Q<<endl;exit(1);}for(int j=1;j<=s;j++){int v=DD[j]-(K[j]*mass)/Q;assert(K[j]*mass%Q==0); if(!can[j][v])bad[j].insert(v);}total++;seen[s]++;bool ac=true;for(U a=F;a;a&=a-1)if(upper[__builtin_ctzll(a)]&F){ac=false;break;}
   if(s*mass==Q && r<n){int tiny=0;for(U a=F;a;a&=a-1){int x=__builtin_ctzll(a);if(__builtin_popcount(unsigned(x))==s){tiny=x;break;}}assert((upper[tiny]|(U(1)<<tiny))==F);}
   if(ac){ant++;if(s<n&&levels[s]!=F){nontriv++;assert(mass*(s+1)<=Q || (long long)mass*s*n<=(long long)Q*(n-s));best[s]=max(best[s],mass);if(r==n)MAXA[s]=max(MAXA[s],mass);}}
   if(s*mass==Q){eq++;equal[s]++;}}
   if(r==n)continue;
   int pivot[7][7]={},pr=0;
   auto reduce=[&](int*v){for(int j=0;j<d;j++)if(pivot[j][j]&&v[j]){int a=v[j];for(int l=j;l<d;l++)v[l]=mod(v[l]-a*pivot[j][l]);}};
   for(U a=F;a&&pr<r;a&=a-1){int x=__builtin_ctzll(a),v[7];copy(C[x],C[x]+d,v);reduce(v);int j=0;while(j<d&&!v[j])j++;if(j<d){int b=inv_[v[j]];for(int l=j;l<d;l++)pivot[j][l]=mod(b*v[l]);pr++;}}
   assert(pr==r);
   array<pair<U,U>,64> a;int z=0;for(int x=0;x<L;x++)if(!(F>>x&1)){int v[7];copy(C[x],C[x]+d,v);reduce(v);int j=0;while(j<d&&!v[j])j++;assert(j<d);int b=inv_[v[j]];U key=0;for(int j=0;j<d;j++)key=key*prime+mod(v[j]*b);a[z++]={key,U(1)<<x};}
   sort(a.begin(),a.begin()+z);for(int i=0;i<z;){int j=i;U add=0;while(j<z&&a[i].first==a[j].first)add|=a[j++].second;if(!(add&1))next.insert(F|add);i=j;}
  }
  cur.swap(next);next.clear();
 }
 for(int j=1;j<=n;j++){cout<<"n,d "<<n<<","<<j<<" deficit coins missing: ";for(int v:bad[j])cout<<v<<"/"<<DD[j]<<" ";cout<<endl;} for(int i=1;i<n;i++)assert(best[i]==max(Q/(i+1),Q*(n-i)/(n*i)));cout<<"antichain traces "<<ant<<" proper-layer candidates "<<nontriv<<" native maxima at rank n";for(int i=1;i<n;i++)cout<<" "<<i<<":"<<MAXA[i]<<"/"<<Q;cout<<endl;
 cout<<"PASS n="<<n<<" all attainable nonempty nonorigin real hyperplane traces="<<total<<" attained equality="<<eq<<" per min:";
 for(int i=1;i<=n;i++)cout<<" "<<i<<":"<<seen[i]<<"/"<<equal[i];cout<<endl;
}
int main(int argc,char**argv){for(int i=1;i<prime;i++)for(int j=1;j<prime;j++)if(i*j%prime==1){inv_[i]=j;break;}int nmax=argc>1?atoi(argv[1]):6;assert(nmax<=6);for(int n=1;n<=nmax;n++)run(n);}
