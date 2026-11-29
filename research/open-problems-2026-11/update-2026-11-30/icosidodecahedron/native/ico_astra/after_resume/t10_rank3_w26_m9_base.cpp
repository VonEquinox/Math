#include "t11_active_exact.hpp"
#include <array>
#include <unordered_map>
#include <set>
#include <map>
#include <vector>
#include <algorithm>
#include <numeric>
using namespace std;using U=uint64_t;
struct C{int nb;U t;vector<int>cut;};
unordered_map<B,C> pmap;
const C &look(B F){
 auto k=pmap.find(F);if(k!=pmap.end())return k->second;
 C r{};B V=63;
 for(;V;){int x=__builtin_ctz(V);int n=reach(F,x);V&=~n;++r.nb;r.t|=U(1)<<n;}
 for(B b=F;b;b&=b-1){int j=__builtin_ctz(b);auto [a,c]=K6[j];int v=reach(F^(1u<<j),a);if(!(v>>c&1))r.cut.push_back(v);}
 return pmap.emplace(F,move(r)).first->second;
}
unordered_map<U,U> bmap;
U span(U s){
 auto it=bmap.find(s);if(it!=bmap.end())return it->second;
 long long M[6][6]{};int rr[6],n=0;
 auto reduce=[&](long long a[6]){
  for(int i=0;i<n;i++){
   int k=rr[i];
   if(!a[k])continue;
   long long q=M[i][k],v=a[k];
   for(int j=0;j<6;j++)a[j]=q*a[j]-v*M[i][j];
   long long g=0;for(int j=0;j<6;j++)g=std::gcd(g,a[j]);if(g)for(int j=0;j<6;j++)a[j]/=g;
  }
  for(int j=0;j<6;j++)if(a[j])return j;return -1;
 };
 for(U t=s;t;t&=t-1){int m=__builtin_ctzll(t);long long a[6];for(int i=0;i<6;i++)a[i]=m>>i&1;int k=reduce(a);if(k>=0){rr[n]=k;for(int j=0;j<6;j++)M[n][j]=a[j];++n;}}
 U O=0;
 for(int m=1;m<64;m++){long long a[6];for(int i=0;i<6;i++)a[i]=m>>i&1;if(reduce(a)<0)O|=U(1)<<m;}
 return bmap[s]=O;
}
bool ext(B F,U h){
 const auto &K=look(F);if(K.cut.empty())return true;
 U p=span(K.t|h);
 for(int c:K.cut)if(p>>c&1)return false;
 return true;
}
int necessary(const vector<B>&g,B Z){
 int m=g.size()+__builtin_popcount(Z),r=m-3;if(r<0)return 0;
 B one=Z;
 for(B v:g)if(__builtin_popcount(v)==1)one|=v;
 auto h=look(one);int q=6-h.nb;
 if(q>r)return 1;
 if(r-q>1)return 5;
 vector<B> L;
 for(B v:g)if(!ext(v,h.t))L.push_back(v);
 if(L.empty())return 5;
 if(r==q)return 2;
 U I=0;
 for(B v:L)I|=look(v|one).t;
 for(B v:L)if(!ext(v,I))return 3;
 return 5;
}
vector<B> glue(const vector<B>&a){
 vector<B> g;
 for(B q:a){
  for(int i=0;i<int(g.size());)if(q&g[i]){q|=g[i];g[i]=g.back();g.pop_back();}else ++i;
  g.push_back(q);
 }
 return g;
}
long long C[11][5][6];long long widths[11][5];
int main(){
 for(auto&e:K6)cin>>e.first>>e.second;
 int N;cin>>N;
 long long seen=0,kept=0;
 for(int z=0;z<N;z++){
  int no,k,n;B Y;cin>>no>>k>>Y>>n;assert(__builtin_popcount(Y)==k+1&&k>=7&&k<=10);
  B F[10];for(int i=0;i<k;i++)cin>>F[i];
  vector<B>Z(n);for(B&W:Z)cin>>W;
  for(int b=0;b<k;b++)for(int m=0;m<(1<<k);m++){
   if(m>>b&1)continue;
   int L=__builtin_popcount((unsigned)m);if(L>4)continue;
   ++widths[k][L];
   vector<B>G;
   for(B v=Y;v;v&=v-1)G.push_back(v&(-v));
   for(int a=0;a<k;a++)if(a!=b&&!(m>>a&1))G.push_back(F[a]);
   G=glue(G);
   for(B d:Z){
    ++seen;int p=necessary(G,d);C[k][L][p]++;
    if(p!=5)continue;
    ++kept;cout<<no<<" "<<b<<" "<<m<<" "<<d<<"\n";
   }
  }
 }
 for(int k=7;k<=10;k++)for(int n=0;n<=4;n++){
  cerr<<k<<" "<<n<<": "<<widths[k][n]<<";";for(int i=0;i<6;i++)cerr<<" "<<C[k][n][i];cerr<<"\n";
 }
 cerr<<"base raw "<<seen<<" kept states "<<kept<<" incidence subspace cache "<<bmap.size()<<"\n";
}
