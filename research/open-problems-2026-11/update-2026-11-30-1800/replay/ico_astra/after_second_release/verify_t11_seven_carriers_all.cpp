#include <iostream>
#include <cstdint>
#include <vector>
#include <array>
#include <set>
#include <map>
#include <algorithm>
#include <cassert>
using namespace std;
using BM=uint32_t;
const BM ALL=(1u<<30)-1;
int pc(BM x){return __builtin_popcount(x);} int nz(BM x){return __builtin_ctz(x);}
struct Sup{BM p,n,z;};
Sup P[30][30][30];BM E[30],Rp[30],Lp[30],Ln[30];
array<array<int,30>,120> G;
vector<int> bset(BM s){vector<int>L;for(;s;s&=s-1)L.push_back(nz(s));return L;}
BM image(BM r,const array<int,30>&p){BM q=0;for(;r;r&=r-1)q|=1u<<p[nz(r)];return q;}
BM flood(BM f,int i){BM d=1u<<i;for(;;){BM b=d;for(BM s=f;s;s&=s-1){BM a=E[nz(s)];if(a&b)d|=a;}if(d==b)return d;}}
bool pure(BM q){for(BM t=q;t;t&=t-1){int j=nz(t),i=nz(E[j]);if(E[j]&~flood(q^(1u<<j),i))return false;}return true;}
BM rem(BM s,BM f){
 for(;;){BM dl=0;for(BM m=ALL^f;m;m&=m-1){int j=nz(m);if(!(s&Lp[j]))dl|=Ln[j];if(!(s&Ln[j]))dl|=Lp[j];}
  BM t=s&~dl;if(s==t)break;s=t;
 }
 for(BM m=f;m;m&=m-1)if(!(s&(Lp[nz(m)]|Ln[nz(m)])))return 0;
 return s;
}
struct Chart{int n;array<int,6> a;vector<int>A,C;int t;};
vector<Chart>T;
array<int,7> J;
set<array<int,6>> car;
bool Q[128];vector<int>P0;
BM q0;array<int,7> v;
void check(const Chart&T0){
 array<int,6> c{};
 for(int i=0;i<6;i++){
  int r=0;for(int j=0;j<7;j++)if(T0.a[i]>>j&1)r|=1<<v[j];
  if(!Q[r])return;
  c[i]=r|(T0.a[i]&128);
 }
 sort(c.begin(),c.end());car.insert(c);
}
void derive(){
 car.clear();P0.clear();fill(Q,Q+128,false);
 assert((P[J[0]][J[1]][J[2]].z&q0)!=q0);
 for(int c=6;c>1;--c)for(int b=c-1;b>0;--b)for(int a=b-1;a>=0;--a){
  const auto z=P[J[a]][J[b]][J[c]];
  if((q0&z.p)&&(q0&z.n))continue;
  int f=0;for(int j=0;j<7;j++)if(z.z>>J[j]&1)f|=1<<j;
  if(!Q[f])P0.push_back(f);
  Q[f]=true;
 }
 for(int x:P0)for(int y:P0)if(pc(x&y)==2)Q[x&y]=true;
 for(const auto&a:T){
  for(int f:P0){
   if(pc(f)!=(int)a.A.size())continue;
   auto I=bset(f),O=bset(127^f);
   do{
    for(unsigned i=0;i<a.A.size();i++)v[a.A[i]]=I[i];
    do{
     for(unsigned i=0;i<a.C.size();i++)v[a.C[i]]=O[i];
     check(a);
    }while(next_permutation(O.begin(),O.end()));
   }while(next_permutation(I.begin(),I.end()));
  }
 }
}
int main(){
 for(int i=0;i<30;i++)cin>>E[i]>>Rp[i]>>Lp[i]>>Ln[i];
 for(int i=0;i<4060;i++){int a,b,c;BM x,y,z;cin>>a>>b>>c>>x>>y>>z;P[a][b][c]={x,y,z};}
 for(auto&g:G)for(auto&i:g)cin>>i;
 int n;cin>>n;vector<BM>Fs(n);for(auto&f:Fs)cin>>f;assert(n==195);
 cin>>n;while(n--){
  Chart r;cin>>r.n;for(int&i:r.a)cin>>i;
  r.t=max_element(r.a.begin(),r.a.end(),[](int a,int b){return pc(a&127)<pc(b&127);})-r.a.begin();
  r.A=bset(r.a[r.t]&127);r.C=bset(127^(r.a[r.t]&127));T.push_back(r);
 }
 long full=0,pu=0,orb=0,car0=0,base0=0,surv=0;
 for(BM q=127;q<(1u<<30);){
  ++full;
  if(pure(q)){
   ++pu;
   bool can=true;
   for(const auto&g:G)if(image(q,g)<q){can=false;break;}
   if(can){
    q0=q;int k=0;for(int j:bset(q))J[k++]=j;
    ++orb;derive();car0+=car.size();
    vector<const array<int,30>*> St;
    for(const auto&g:G)if(image(q,g)==q)St.push_back(&g);
    BM R0[128];
    R0[0]=~0u;for(int i=1;i<128;i++)R0[i]=R0[i&(i-1)]&Rp[J[nz(i)]];
    for(BM f:Fs){
     if(f&q)continue;
     bool k=true;for(auto p:St)if(image(f,*p)<f){k=false;break;}if(!k)continue;
     ++base0;
     BM U[128]={};bool seen[128]={};
     for(const auto&c:car){
      BM R[6];bool z=true;
      for(int i=0;i<6;i++){
       int g=127^(c[i]&127);
       if(!seen[g]){seen[g]=true;U[g]=rem(R0[g],f);}R[i]=U[g];
       if(!R[i]){z=false;break;}
      }
      if(!z)continue;
      for(int j=0;j<7;j++){
       BM rs=0;for(int i=0;i<6;i++)if(!(c[i]>>j&1))rs|=R[i];
       if(Rp[J[j]]&~rs){z=false;break;}
      }
      if(!z)continue;
      ++surv;
      cout<<q<<" "<<f;
      for(int i:c){BM a=i>>7?1u<<30:0;for(int j:bset(i&127))a|=1u<<J[j];cout<<" "<<a;}
      cout<<"\n";
     }
    }
   }
  }
  BM h=q&-q,z=q+h;q=z|(((z^q)>>2)/h);
 }
 cerr<<"explicit total seven "<<full<<" pure "<<pu<<" pure H3 reps "<<orb<<" real hull with permitted source embeddings total "<<car0<<" disjoint small4 mask pairs "<<base0<<" simultaneous support survivors "<<surv<<"\n";
}
