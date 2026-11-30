#include <iostream>
#include <vector>
#include <array>
#include <algorithm>
#include <map>
#include <set>
#include <cassert>
#include <cstdint>
using namespace std;
using B=uint32_t;
const B ALL=(1u<<30)-1, F20=(1u<<20)-1,V19=(1u<<19)-1;
int pc(B a){return __builtin_popcount(a);}int fst(B a){return __builtin_ctz(a);}
struct Ch{int typ;int r[10];B C[19];int k[19];int S[4];B elig[16];};
B K[30],G[30],Gi[30],R[20],Ap[30],An[30];int ku[30];
struct Opt{B v,need,nodes;int size;};
int b,c;map<pair<int,int>,long long>TT;
B b0mask;Ch*T;
B reach(B h,int v){B D=1u<<v,C=0;while(D!=C){C=D;for(B q=h;q;q&=q-1)if(K[fst(q)]&C)D|=K[fst(q)];}return D;}
bool pure(B h){
 for(B q=h;q;q&=q-1){int j=fst(q);if(K[j]&~reach(h^(1u<<j),ku[j]))return false;}
 return true;
}
B trim(B x,B d){
 B y=x^1;while(x!=y){y=x;for(B r=ALL^d;r;r&=r-1){int j=fst(r);if(!(x&Ap[j]))x&=~An[j];if(!(x&An[j]))x&=~Ap[j];}}
 for(B r=d;r;r&=r-1)if(!(x&(Ap[fst(r)]|An[fst(r)])))return 0;
 return x;
}
bool square(B u,int bb){
 // Four-cycle physically all known shared endpoints. For a fifth edge,
 // require it to be incident to the root b.
 B bz=1u<<bb;
 for(B near=u;near;near&=near-1){
  int j=fst(near);if(pc(G[j])!=2||!(G[j]&bz))continue;
  for(B pair=near&(near-1);pair;pair&=pair-1){
   int k=fst(pair);if(pc(G[k])!=2||!(G[k]&bz)||G[j]==G[k])continue;
   B x=G[j]^bz,y=G[k]^bz;
   for(B r=u&~((1u<<j)|(1u<<k));r;r&=r-1){
    int g=fst(r);if(pc(G[g])!=2||!(G[g]&x)||(G[g]&bz))continue;B w=G[g]^x;
    if(!w||w==y)continue;
    for(B s=u&~((1u<<j)|(1u<<k)|(1u<<g));s;s&=s-1){
     int h=fst(s);if(G[h]!=(w|y))continue;
     B rest=u^((1u<<j)|(1u<<k)|(1u<<g)|(1u<<h));
     if(!rest||((Gi[fst(rest)]&bz)!=0))return true;
    }
   }
  }
 }
 return false;
}
bool aug(B e,const B*O,int i,int*A,B&seen){
 for(B q=e&~seen;q;q&=q-1){
  unsigned k=fst(q);if(seen>>k&1)continue;seen|=1u<<k;
  if(A[k]<0||aug(O[A[k]],O,A[k],A,seen)){A[k]=i;return true;}
 }
 return false;
}
bool match(const B*O){
 int jj[19];for(int j=0;j<19;j++)jj[j]=-1;
 for(int pi=0;pi<20;pi++)if(pi!=b){B seen=0;if(!aug(O[pi],O,pi,jj,seen))return false;}
 return true;
}
int P0=0;
void term(const array<Opt,3>&m){
 B D[10]={},R0[10];B maskF[4]={m[0].v,m[1].v,m[2].v,1u<<c};
 int req[20]={};for(int i=0;i<3;i++)for(B x=m[i].need;x;x&=x-1)req[fst(x)]|=1<<i;
 for(B x=G[c]&~(1u<<b);x;x&=x-1)req[fst(x)]|=8;
 B U[20];
 for(int j=0;j<20;j++)U[j]=T->elig[req[j]];
 if(!match(U))return;
 TT[{T->typ,1}]++;
 for(int i=0;i<10;i++){
  for(int k=0;k<4;k++)if(!(T->r[i]>>k&1))D[i]|=maskF[k];
  R0[i]=trim(~0u,D[i]);if(!R0[i])return;
 }
 for(int j=0;j<20;j++){
  if(j==b)continue;
  B e=0;
  for(B t=U[j];t;t&=t-1){
   int k=fst(t);bool ok=true;B RR=0;
   for(B u=T->C[k];u;u&=u-1){int i=fst(u);B at=trim(R0[i]&R[j],D[i]);if(!at){ok=false;break;}RR|=at;}
   if(ok&&(j>=14||!(R[j]&~RR)))e|=1u<<k;
  }
  U[j]=e;
 }
 if(!match(U))return;
 TT[{T->typ,2}]++;
 cout<<P0<<" "<<b<<" "<<c<<" "<<m[0].v<<" "<<m[1].v<<" "<<m[2].v;
 for(int j=0;j<20;j++)cout<<" "<<U[j];
 cout<<"\n";
}
void run(Ch& ch,const vector<B>&F,const vector<int>&Bs){
 T=&ch;
 for(int bb:Bs)for(int r=0;r<30;r++){
  b=bb;c=r;b0mask=1u<<b;
  if(pc(G[c]&~b0mask)>ch.S[3])continue;
  array<vector<Opt>,3>V;
  int max_size[3]={};
  for(B q:F){
   if(q>>c&1)continue;
   int k=pc(q);
   if(!pure(q|(1u<<c)))continue;
   B need=0,nodes=0;
   for(B x=q;x;x&=x-1){int j=fst(x);need|=G[j];nodes|=K[j];}
   need&=~b0mask;
   for(int i=0;i<3;i++){
    int s=ch.S[i];
    if(pc(need)>s||k>min(5,s+1))continue;
    if(k>s&&!square(q,b))continue;
    V[i].push_back({q,need,nodes,k});max_size[i]=max(max_size[i],k);
   }
  }
  if(max_size[0]+max_size[1]+max_size[2]<10)continue;
  for(auto a:V[0])for(auto d:V[1]){
   if((a.v&d.v)||a.size+d.size+max_size[2]<10)continue;
   for(auto e:V[2]){
    if((e.v&(a.v|d.v))||a.size+d.size+e.size<10||((a.nodes|d.nodes|e.nodes|K[c])!=63))continue;
    TT[{ch.typ,0}]++;
    term({a,d,e});
   }
  }
 }
}
int main(){
 int n;cin>>n;vector<Ch>C(n);
 for(auto&c:C){
  cin>>c.typ;for(auto&u:c.r)cin>>u;for(auto&u:c.C)cin>>u;for(auto&u:c.k)cin>>u;
  fill(c.S,c.S+4,0);fill(c.elig,c.elig+16,0);
  for(int i=0;i<19;i++){for(int k=0;k<4;k++)if(c.k[i]>>k&1)c.S[k]++;for(int k=0;k<16;k++)if((c.k[i]&k)==k)c.elig[k]|=1u<<i;}
 }
 for(int j=0;j<30;j++){int a,b;cin>>a>>b;K[j]=1<<a|1<<b;ku[j]=a;}
 cin>>n;vector<int>B0(n);for(auto&w:B0)cin>>w;
 for(auto&w:G)cin>>w;for(auto&w:Gi)cin>>w;for(auto&w:R)cin>>w;for(auto&w:Ap)cin>>w;for(auto&w:An)cin>>w;
 cin>>n;assert(n==8011);vector<B>F(n);for(auto&w:F)cin>>w;assert(cin);
 for(P0=0;P0<(int)C.size();P0++)run(C[P0],F,B0);
 for(auto [x,y]:TT)cerr<<"root9="<<x.first<<" level="<<x.second<<":"<<y<<" ";cerr<<"\n";
}
