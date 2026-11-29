#include <array>
#include <vector>
#include <map>
#include <algorithm>
#include <cstdint>
#include <cassert>
#include <iostream>
using namespace std;using B=uint32_t;
B raw[65536],rr[16];B touch[32];
vector<pair<B,B>>C;
map<uint32_t,bool>memo;
bool square(B a,B b,B c,B d) { // columns a,b and c,d
 B A=raw[a],B0=raw[b],C0=raw[c],D=raw[d];
 B X=~(A|B0),Y=~(C0|D),p=A&~B0,q=B0&~A,u=C0&~D,v=D&~C0;
 if(((X|q)&u)|((X|p)&v)|((p|q)&Y))return false;
 a|=d;b|=c;if(a==b)return true;
 if(a>b)swap(a,b);
 auto key=(a<<16)|b;
 if(auto k=memo.find(key);k!=memo.end())return k->second;
 auto U=a&~b,V=b&~a;
 for(auto [p,q]:C)if((p&a)==p&&(q&b)==q){U&=~p;V&=~q;if(!(U|V))break;}
 return memo[key]=!(U|V);
}
using V6=array<B,6>;using V4=array<B,4>;
B TT(B s){B z=0;while(s){z|=touch[__builtin_ctz(s)];s&=s-1;}return z;}
const int ids[16][3]={
 {0,2,-1},{0,3,-1},{0,4,-1},{1,2,-1},{1,3,-1},{1,4,-1},
 {5,7,-1},{5,8,-1},{5,9,-1},{6,7,-1},{6,8,-1},{6,9,-1},
 {0,5,10},{0,6,10},{1,5,10},{1,6,10}
};
int main(){
 for(auto &q:rr)cin>>q;for(auto&q:touch)cin>>q;
 for(int i=1;i<65536;i++){int b=i&(-i);raw[i]=raw[i^b]|rr[__builtin_ctz(b)];}
 int n;cin>>n;while(n--){B a,b;cin>>a>>b;C.emplace_back(a,b);C.emplace_back(b,a);}
 cin>>n;long long grids=0,rc=0,alloc=0,layouts=0,last=0,surv=0;
 for(int it=0;it<n;it++){
  array<B,16>A;for(B &u:A)cin>>u;
  map<B,vector<V6>>G;
  for(B m=0;m<65536;m++)if(__builtin_popcount(m)==6){
   V6 w;int k=0;for(B u=m;u;u&=u-1)w[k++]=A[__builtin_ctz(u)];
   sort(w.begin(),w.end());
   do{
    // w[0..2],w[3..5]; columns can always sort first row.
    if(w[0]>w[1]||w[1]>w[2])continue;
    if(!square(w[0],w[3],w[1],w[4])||!square(w[0],w[3],w[2],w[5])||!square(w[1],w[4],w[2],w[5]))continue;
    G[m].push_back(w);
   }while(next_permutation(w.begin(),w.end()));
  }
  grids+=G.size();bool has2=false;
  for(auto h=G.begin();h!=G.end();h++)for(auto j=next(h);j!=G.end();j++){
   if(h->first&j->first)continue;
   has2=true;B m=65535^h->first^j->first;
   V4 w;int k=0;for(B z=m;z;z&=z-1)w[k++]=A[__builtin_ctz(z)];
   sort(w.begin(),w.end());
   do{
    if(!square(w[0],w[2],w[1],w[3]))continue;
    ++alloc;
    for(auto&v:h->second)for(auto&u:j->second){
     array<B,16>W;for(int i=0;i<6;i++){W[i]=raw[v[i]];W[6+i]=raw[u[i]];}for(int i=0;i<4;i++)W[12+i]=raw[w[i]];
     ++layouts;
     B R[11];for(B &q:R)q=~B(0);
     for(int i=0;i<16;i++)for(int a:ids[i])if(a>=0)R[a]&=W[i];
     bool ok=true;
     for(int i=0;i<16;i++){
      B p=0;for(int a:ids[i])if(a>=0)p|=R[a];
      if((p&W[i])!=W[i]){ok=false;break;}
     }
     if(!ok)continue;++last;
     // The sole off-axis original source has nonzero residual on every true failure.
     if(__builtin_popcount(TT(R[10]))<11)continue;
     ++surv;cout<<it;
     for(B x:v)cout<<" "<<x;
     for(B x:u)cout<<" "<<x;
     for(B x:w)cout<<" "<<x;
     cout<<"\n";
    }
   }while(next_permutation(w.begin(),w.end()));
  }
  rc+=has2;
 }
 cerr<<"portfolios "<<n<<" single 2x3 subsets "<<grids<<" two disjoint portfolios "<<rc<<" with third square "<<alloc<<" aligned "<<layouts<<" literal carries "<<last<<" active lone "<<surv<<"\n";
return 0;
}
