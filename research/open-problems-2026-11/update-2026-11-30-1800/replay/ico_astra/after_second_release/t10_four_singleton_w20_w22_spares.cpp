#include <iostream>
#include <vector>
#include <array>
#include <algorithm>
#include <map>
#include <set>
#include <cassert>
#include <cstdint>
using namespace std;using B=uint32_t;
int pc(B x){return __builtin_popcount(x);}int fst(B x){return __builtin_ctz(x);}
struct Ch{int N,id,s[4];};
struct Opt{B m,nodes;int k,e;};
B K[30],G[30],Gi[30];int U[30];
int N,d,w,idx;
B flood(B m,int a){B x=1u<<a,t=0;while(t!=x){t=x;for(B y=m;y;y&=y-1)if(K[fst(y)]&t)x|=K[fst(y)];}return x;}
bool pure(B x){for(B y=x;y;y&=y-1){int a=fst(y);if(K[a]&~flood(x^(1u<<a),U[a]))return false;}return true;}
bool square(B u,int b){
 B z=1u<<b;
 for(B L=u;L;L&=L-1){
  int p=fst(L);if(pc(G[p])!=2||!(G[p]&z))continue;B x=G[p]^z;
  for(B R=L&(L-1);R;R&=R-1){
   int q=fst(R);if(pc(G[q])!=2||!(G[q]&z)||G[p]==G[q])continue;B y=G[q]^z;
   B T=u^((1u<<p)|(1u<<q));
   for(B A=T;A;A&=A-1){
    int r=fst(A);if(pc(G[r])!=2||!(G[r]&x)||(G[r]&z))continue;B v=G[r]^x;
    if(!v||v==y)continue;
    for(B C=T^(1u<<r);C;C&=C-1){
     int s=fst(C);if(G[s]!=(v|y))continue;
     B off=T^((1u<<r)|(1u<<s));
     if(!off||(Gi[fst(off)]&z))return true;
    }
   }
  }
 }
 return false;
}
int need(B f,int b,int s){
 B T=0,H=0;for(B x=f;x;x&=x-1){int i=fst(x);T|=G[i];if(pc(G[i])==2)H|=1u<<i;}
 B om=~(1u<<b);
 if(pc(T&om)<=s)return 0;
 for(B x=H;d>0&&x;x&=x-1){
  int i=fst(x);B g=0;for(B y=f^(1u<<i);y;y&=y-1)g|=G[fst(y)];
  if(pc(g&om)+1<=s)return 1;
 }
 for(B x=H;d>=2&&x;x&=x-1)for(B y=x&(x-1);y;y&=y-1){
  int i=fst(x),j=fst(y);B g=0;for(B z=f^(1u<<i)^(1u<<j);z;z&=z-1)g|=G[fst(z)];
  if(pc(g&om)+2<=s)return 2;
 }
 return d+1;
}
long long cct=0;map<pair<int,int>,long long>CC;
void run(const Ch&h,const vector<B>&F,const vector<int>&B0){
 for(int b:B0)for(int c=0;c<30;c++){
  int sc=need(1u<<c,b,h.s[3]);if(sc>d)continue;
  int mx[3]={};array<vector<Opt>,3>O;
  for(B x:F){
   int k=pc(x);if(x>>c&1||!pure(x|(1u<<c)))continue;
   B node=0;for(B y=x;y;y&=y-1)node|=K[fst(y)];
   bool sq=square(x,b);
   for(int i=0;i<3;i++){
    int n=h.s[i];
    if(k>min(5,n+1)||(k>n&&!sq))continue;
    int t=need(x,b,n);if(t+sc>d)continue;
    O[i].push_back({x,node,k,t});mx[i]=max(mx[i],k);
   }
  }
  if(mx[0]+mx[1]+mx[2]<10)continue;
  for(auto a:O[0])for(auto y:O[1]){
   if(a.m&y.m||a.e+y.e+sc>d||a.k+y.k+mx[2]<10)continue;
   for(auto z:O[2]){
    if((a.m|y.m)&z.m||a.e+y.e+z.e+sc>d||a.k+y.k+z.k<10||((a.nodes|y.nodes|z.nodes|K[c])!=63))continue;
    CC[{N,d}]++;cct++;
    if(cct<=200000)cout<<idx<<" "<<w<<" "<<N<<" "<<d<<" "<<h.id<<" "<<b<<" "<<c<<" "<<a.m<<" "<<y.m<<" "<<z.m<<" "<<sc<<" "<<a.e<<" "<<y.e<<" "<<z.e<<"\n";
   }
  }
 }
}
int main(){
 int n;cin>>n;vector<Ch>C(n);for(auto&a:C){cin>>a.N>>a.id;for(int&b:a.s)cin>>b;}
 for(int i=0;i<30;i++){int a,b;cin>>a>>b;K[i]=1u<<a|1u<<b;U[i]=a;}
 cin>>n;vector<B>F(n);for(B&i:F)cin>>i;
 cin>>n;for(idx=0;idx<n;idx++){
  int r,m;cin>>w>>N>>d>>r>>m;vector<int>B0(m);for(int&i:B0)cin>>i;for(B&i:G)cin>>i;for(B&i:Gi)cin>>i;
  for(auto&a:C)if(a.N==N)run(a,F,B0);
 }
 cerr<<"checked support only joint legal physical singleton assignments "<<cct<<"\n";
 for(auto [p,n]:CC)cerr<<p.first<<","<<p.second<<":"<<n<<" ";cerr<<"\n";
}
