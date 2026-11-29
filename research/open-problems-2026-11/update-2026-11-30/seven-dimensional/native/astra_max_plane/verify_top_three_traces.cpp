// Exhaust every attainable nonempty trace on the top three layers, including nonmaximal traces.
// Use exact affine flats via rank; prime 251 exceeds all 0/1 minor determinants of orders <=8
// (Hadamard on augmented +/- matrix bound (r+1)^((r+1)/2)/2^r < 251). For n<=7.
// Trace bitsets use native upper points only; project every forbidden point as well.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <unordered_set>
#include <vector>
using namespace std; using U=uint64_t;constexpr int p=251; using Vec=array<int,8>;int inv[p];
int rmod(int a){a%=p;return a<0?a+p:a;}
void run(int n){
 int d=n-2,N=1<<n,full=N-1;
 vector<Vec> v(N);vector<int> V,idx(N,-1);
 for(int x=0;x<N;x++){v[x][0]=1;for(int j=0;j<n;j++)v[x][j+1]=x>>j&1;
 if(__builtin_popcount(unsigned(x))>=d){idx[x]=V.size();V.push_back(x);}}
 auto make=[&](const vector<int>&c,int b){U H=0;for(int x=0;x<N;x++){int s=0;for(int j=0;j<n;j++)if((full^x)>>j&1)s+=c[j];if(s==b){assert(idx[x]>=0);H|=U(1)<<idx[x];}}assert(H);return H;};
 vector<U> catalogue;unordered_set<U> tight;
 for(int z=0;z<n;z++){vector<int> c(n,1);c[z]=-1;tight.insert(make(c,0));c[z]=0;tight.insert(make(c,1));
 for(int j=z+1;j<n;j++){c[j]=0;tight.insert(make(c,0));c[j]=1;}}
 tight.insert(make(vector<int>(n,1),2));
 for(U H:tight)catalogue.push_back(H);
 for(int I=0;I<N;I++){vector<int> c(n,1);for(int j=0;j<n;j++)if(I>>j&1)c[j]=2;catalogue.push_back(make(c,2));}
 vector<int> y;for(int x:V){int t=__builtin_popcount(unsigned(full^x)); y.push_back(t==0?(n-2)*(n-1):t==1?n-2:2);}
 unordered_set<U> layer{0},next,found; long long count=0;
 for(int r=0;r<=n;r++){
  for(U H:layer){
   if(r){count++;int w=0;for(U f=H;f;f&=f-1)w+=y[__builtin_ctzll(f)];
    assert(w<=n*(n-1));if(w==n*(n-1)){assert(tight.count(H));found.insert(H);}
    bool ok=false;for(U a:catalogue)if(!(H&~a)){ok=true;break;}assert(ok);}
   if(r==n)continue;
   Vec zero{},vv;array<Vec,8> P{};int rank=0;
   auto red=[&](Vec a){for(int j=0;j<=n;j++)if(a[j]&&P[j][j]){int t=a[j];for(int i=j;i<=n;i++)a[i]=rmod(a[i]-t*P[j][i]);}return a;};
   auto norm=[&](Vec &a){int j=0;while(j<=n&&!a[j])j++;if(j<=n){int t=inv[a[j]];for(int i=j;i<=n;i++)a[i]=rmod(t*a[i]);}return j;};
   for(U x=H;x&&rank<r;x&=x-1){vv=red(v[V[__builtin_ctzll(x)]]);int j=norm(vv);if(j<=n)P[j]=vv,rank++;}assert(rank==r);
   map<Vec,pair<U,bool>> cl;
   for(int x=0;x<N;x++){if(idx[x]>=0&&(H>>idx[x]&1))continue;vv=red(v[x]);assert(norm(vv)<=n);auto& [bits,forbid]=cl[vv];if(idx[x]>=0)bits|=U(1)<<idx[x];else forbid=true;}
   for(auto &[key,res]:cl)if(!res.second&&res.first)next.insert(H|res.first);
  }layer.swap(next);next.clear();
 }
 assert(found==tight);cout<<"native top-three n="<<n<<" all allowable nonempty traces="<<count<<" all dominated; tight="<<tight.size()<<" (all found) PASS\n"<<flush;
}
int main(int ac,char**av){int nmax=ac>1?atoi(av[1]):7;assert(nmax<=7);for(int i=1;i<p;i++){for(int j=1;j<p;j++)if(i*j%p==1){inv[i]=j;break;}assert(inv[i]);}for(int n=4;n<=nmax;n++)run(n);}
