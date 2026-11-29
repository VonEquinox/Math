#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace std;
using ll=long long;
ll powm(ll a,ll n,ll p){ll x=1;for(;n;n>>=1,a=a*a%p)if(n&1)x=x*a%p;return x;}
bool prime(int p){if(p<2)return false;for(int k=2;(ll)k*k<=p;k++)if(p%k==0)return false;return true;}
vector<int> pf(int n){vector<int> o;for(int k=2;k*k<=n;k++)if(n%k==0){o.push_back(k);while(n%k==0)n/=k;}if(n>1)o.push_back(n);return o;}
int main(int argc,char **argv){
 if(argc<2)return 1;
 vector<int> orders;
 for(int n=8;n<=atoi(argv[1]);++n)orders.push_back(n);
 for(int i=2;i<argc;++i)orders.push_back(atoi(argv[i]));
 for(int n:orders){
  int p=(100000003/n)*n+1;while(!prime(p))p+=n;
  ll t;auto f=pf(n);for(int a=2;;a++){t=powm(a,(p-1)/n,p);bool ok=true;for(int k:f)if(powm(t,n/k,p)==1)ok=false;if(ok)break;}
  vector<ll> z(n,1);for(int i=1;i<n;i++)z[i]=z[i-1]*t%p;
  vector<ll> iv(n);for(int i=1;i<n;i++)iv[i]=powm((z[i]+p-1)%p,p-2,p);
  int h=11*n/30;
  if(h<7)continue;
  for(int d=1;d<=h;d++){
   vector<pair<int,pair<int,int>>> rows;
   rows.reserve(h*(h-1)/2);
   for(int i=1;i<=h;i++)if(i!=d)
    for(int j=i+1;j<=h;j++)if(j!=d){
     // For two lines through common p, ratios (z^i+z^j−1−z^d)/(z^{i+j}−z^d) agree.
     // The common z^d factor in the denominator can be dropped.
     int s=(i+j-d+n)%n;if(!s)continue;
     ll w=(z[i]+z[j]-1-z[d]+p)%p;
     rows.push_back({(int)(w*iv[s]%p),{i,j}});
    }
   sort(rows.begin(),rows.end());
   for(int g=0,u;g<(int)rows.size();g=u){
    u=g+1;while(u<(int)rows.size()&&rows[u].first==rows[g].first)u++;
    for(int a=g;a<u;a++)for(int b=a+1;b<u;b++)for(int c=b+1;c<u;c++){
      vector<pair<int,int>> chords{{0,d},rows[a].second,rows[b].second,rows[c].second};
      vector<pair<int,int>> endpoints;for(int i=0;i<4;i++)for(int v:{chords[i].first,chords[i].second})endpoints.push_back({v,i});
      sort(endpoints.begin(),endpoints.end());bool distinct=true;for(int i=1;i<8;i++)if(endpoints[i-1].first==endpoints[i].first)distinct=false;if(!distinct)continue;
      int j=1;while(endpoints[j].second!=endpoints[0].second)j++;
      if(j%2==0)continue;bool ext=true;
      for(int i=0;i<8;i++)if(endpoints[i].second!=endpoints[(j-i+8)%8].second)ext=false;
      if(!ext)continue;
      cout<<n;for(auto [i,j]:chords)cout<<" "<<i<<" "<<j;cout<<"\n";
    }
   }
  }
 }
}
