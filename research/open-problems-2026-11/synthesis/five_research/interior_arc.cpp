#include <algorithm>
#include <iostream>
#include <vector>
#include <unordered_map>
using namespace std;
using ll=long long;
ll powm(ll a,ll n,ll p){ll x=1;while(n){if(n&1)x=x*a%p;a=a*a%p;n>>=1;}return x;}
bool prime(int p){for(int k=2;k*k<=p;k++)if(p%k==0)return false;return p>=2;}
vector<int> pf(int n){vector<int>(0);vector<int>o;for(int k=2;k*k<=n;k++)if(n%k==0){o.push_back(k);while(n%k==0)n/=k;}if(n>1)o.push_back(n);return o;}
int main(){
 for(int n:{12,18,24,30,36,42,48,60,72,84,90,96,120,168,180,210,240,420}){
  int p=1000000/n*n+1;while(!prime(p))p+=n;
  ll t;auto f=pf(n);for(int a=2;;a++){t=powm(a,(p-1)/n,p);bool ok=true;for(int k:f)if(powm(t,n/k,p)==1)ok=false;if(ok)break;}
  vector<ll> z(n,1);for(int i=1;i<n;i++)z[i]=z[i-1]*t%p;
  vector<int> iv(p);iv[1]=1;for(int i=2;i<p;i++)iv[i]=p-(ll)(p/i)*iv[p%i]%p;
  for(int b=4;b<=n/2-3;b++){
   unordered_map<int,vector<pair<int,int>>> groups;
   for(int i=1;i<b;i++)for(int j=b+1;j<=n/2;j++){
    int q=(z[(i+j)%n]-z[b]+p)%p;
    if(!q)continue;
    int s=(z[i]+z[j]-1-z[b]+p)%p;
    int k=(ll)s*iv[q]%p;
    groups[k].push_back({i,j});
   }
   for(auto& [key,g]:groups)for(int i=0;i<(int)g.size();i++)for(int j=i+1;j<(int)g.size();j++)if(g[i].first<g[j].first&&g[i].second<g[j].second)
    for(int k=j+1;k<(int)g.size();k++)if(g[j].first<g[k].first&&g[j].second<g[k].second)
     cout<<n<<" "<<b<<" "<<g[i].first<<" "<<g[i].second<<" "<<g[j].first<<" "<<g[j].second<<" "<<g[k].first<<" "<<g[k].second<<"\n";
  }
 }
}
