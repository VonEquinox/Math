#include <array>
#include <vector>
#include <iostream>
#include <map>
#include <algorithm>
#include <cstdint>
#include <numeric>
using namespace std;
using B=uint32_t;using L=uint64_t;
const B FULL=(1u<<30)-1, ALL=(1u<<20)-1;
int pc(B a){return __builtin_popcount(a);}int ft(B a){return __builtin_ctz(a);}
struct C{int a[10],s[4],l[20];B q[20],cap[16];};
struct T{B y,r,v;L con,cut;};
B K[30],J[30],G[30],Gi[30],Sup[21],A[30],Z[30],Req[21],U0[10];int v0[30];
const int p=1009;
B closure(B f,int v){
 B x=1u<<v,z=0;
 while(x!=z){
  z=x;
  for(B k=f;k;k&=k-1){int j=ft(k);if(K[j]&z)x|=K[j];}
 }
 return x;
}
bool nb(B f){
 for(B a=f;a;a&=a-1){int j=ft(a);if(K[j]&~closure(f^(a&-a),v0[j]))return false;}
 return true;
}
T option(B f,int b){
 T x={f,0,0,0,0};
 for(B a=f;a;a&=a-1){int i=ft(a);x.r|=G[i];x.v|=K[i];}
 x.r&=~(1u<<b);
 B n=63;
 while(n){auto v=closure(f,ft(n));x.con|=1ull<<v;n&=~v;}
 for(B a=f;a;a&=a-1){
  int i=ft(a);auto v=closure(f^(a&-a),v0[i]);
  if(K[i]&~v)x.cut|=1ull<<v;
 }
 return x;
}
bool square(B f,int b){
 const B r=1u<<b;
 for(B x=f;x;x&=x-1){
  B i=x&-x;int a=ft(i);
  if(pc(G[a])!=2||!(G[a]&r))continue;
  for(B y=x^i;y;y&=y-1){
   B j=y&-y;int c=ft(j);
   if(pc(G[c])!=2||!(G[c]&r))continue;
   B y0=G[a]^r,y1=G[c]^r,F=f^i^j;
   for(B s=F;s;s&=s-1){
    B h=s&-s;int k=ft(s);
    if(pc(G[k])!=2||(G[k]&r)||!(G[k]&y0))continue;
    B z=G[k]^y0;
    if(z==y1)continue;
    for(B q=F^h;q;q&=q-1){
     B w=q&-q;int e=ft(w);if(G[e]!=(z|y1))continue;
     if(Gi[ft(F^h^w)]&r)return true;
    }
   }
  }
 }
 return false;
}
int inv[p];
struct D{
 array<array<int,6>,6>r{};
 bool reduce(unsigned x,bool insert){
  array<int,6>v;
  for(int k=0;k<6;k++)v[k]=x>>k&1;
  for(int k=0;k<6;k++){
   if(!v[k])continue;
   if(!r[k][k]){
    if(insert){int u=inv[v[k]];for(int i=k;i<6;i++)r[k][i]=(u*v[i])%p;}
    return false;
   }
   int a=v[k];for(int i=k;i<6;i++)v[i]=(v[i]-a*r[k][i]%p+p)%p;
  }
  return true;
 }
};
bool coflow(T a,T b,T c,T d){
 L m=a.con|b.con|c.con|d.con, q=a.cut|b.cut|c.cut|d.cut;
 D A0;
 for(;m;m&=m-1)A0.reduce(__builtin_ctzll(m),true);
 for(;q;q&=q-1)if(A0.reduce(__builtin_ctzll(q),false))return false;
 return true;
}
bool aug(int j,vector<B>const&M,int *w,B &v){
 for(B x=M[j]&~v;x;x&=x-1){
  int s=ft(x);if(v>>s&1)continue;v|=1u<<s;
  if(w[s]<0||aug(w[s],M,w,v)){w[s]=j;return true;}
 }
 return false;
}
bool hall(vector<B>M){
 sort(M.begin(),M.end(),[](B a,B b){return pc(a)<pc(b);});
 int w[20];fill(w,w+20,-1);
 for(unsigned i=0;i<M.size();i++){B v=0;if(!aug(i,M,w,v))return false;}
 return true;
}
B trim(B u,B nz){
 B old=~u;
 while(old!=u){
  old=u;for(B x=FULL^nz;x&&u;x&=x-1){
   int j=ft(x);
   if(!(u&A[j]))u&=~Z[j];
   if(!(u&Z[j]))u&=~A[j];
  }
 }
 if(!u)return 0;
 for(B x=nz;x;x&=x-1)if(!(u&(A[ft(x)]|Z[ft(x)])))return 0;
 return u;
}
L stats[10];B needNZ[10],allowed[10];
bool dfs(C const&H,int b,B sub,int cs,B *U,vector<B>const& M,vector<int>const& R,L& work){
 ++work;
 if(sub==0)return true;
 int ix=-1;B S0=0;int w=100;
 array<array<B,10>,19> next{};
 for(B y=sub;y;y&=y-1){
  int i=ft(y),r=R[i];B W=0;
  for(B x=M[i]&~B(cs);x;x&=x-1){
   int t=ft(x);B all=0;bool good=true;
   for(B f=H.q[t];f;f&=f-1){
    int k=ft(f);B a=U[k]&Sup[r];
    if((a=trim(a,needNZ[k]))==0){good=false;break;}
    all|=a;
   }
   if(good&&(Req[r]&~all)==0)W|=1u<<t;
  }
  if(!W)return false;
  if(pc(W)<w){w=pc(W);ix=i;S0=W;}
 }
 int r=R[ix];
 for(B x=S0;x;x&=x-1){
  int t=ft(x);array<B,10>Cp;
  copy(U,U+10,Cp.begin());
  for(B f=H.q[t];f;f&=f-1){int k=ft(f);Cp[k]=trim(U[k]&Sup[r],needNZ[k]);}
  if(dfs(H,b,sub^(1u<<ix),cs|int(x&-x),Cp.data(),M,R,work))return true;
 }
 return false;
}
bool solve(C const&H,int b,array<int,21> const&F,bool extra,L&work){
 vector<int> R;
 vector<B>M;
 for(int j=0;j<int(20+extra);j++)if(j!=b){
  B d=H.cap[F[j]];
  if(!d)return false;
  R.push_back(j);M.push_back(d);
 }
 if(!hall(M))return false;
 ++stats[4];
 return dfs(H,b,(1u<<R.size())-1,0,allowed,M,R,work);
}
bool check(C const&H,int b,T p0,T p1,T p2,T p3,L& work){
 const T V[4]={p0,p1,p2,p3};
 array<int,21> F{};
 for(int h=0;h<4;h++)for(B x=V[h].r;x;x&=x-1)F[ft(x)]|=1<<h;
 for(int i=0;i<10;i++){
  B f=0;for(int h=0;h<4;h++)if(!(H.a[i]>>h&1))f|=V[h].y;
  needNZ[i]=f;allowed[i]=trim(~0u,f);
  if(!allowed[i])return false;
 }
 if(solve(H,b,F,false,work))return true;
 // Additional exclusive output on an existing, originally exterior column:
 // its mandatory residual positive positions may be shared across the two.
 for(int j=14;j<20;j++){
  auto tmp=Req[j];if(!tmp)continue;
  Req[j]=0;
  bool ok=solve(H,b,F,false,work);
  Req[j]=tmp;
  if(ok)return true;
 }
 // Additional exclusive output on a previously internally covered column:
 // drop the two reusable ends as requirements for this one target only.
 for(int h=0;h<4;h++)for(B x=V[h].y;x;x&=x-1){
  int j=ft(x);if(pc(G[j])!=2)continue;
  B a=0;
  for(B y=V[h].y^(1u<<j);y;y&=y-1)a|=G[ft(y)];
  auto C0=F;
  for(B r=G[j]&~a&~(1u<<b);r;r&=r-1)C0[ft(r)]^=1<<h;
  C0[20]=1<<h;Sup[20]=J[j];Req[20]=0;
  if(solve(H,b,C0,true,work))return true;
 }
 // Duplicate a reusable actual shape, with label ownership split in every way.
 for(int j=0;j<14;j++)if(j!=b&&pc(F[j])>=2){
  int f=F[j],e=f&-f,g=f^e;
  for(int h=g;h;h=(h-1)&g){
   auto C0=F;
   C0[j]=f^h;C0[20]=h;Sup[20]=Sup[j];Req[20]=Req[j];
   if(solve(H,b,C0,true,work))return true;
  }
 }
 return false;
}
int main(){
 inv[1]=1;
 for(int a=2;a<p;a++)inv[a]=p-(p/a)*inv[p%a]%p;
 int n;cin>>n;vector<C>C0(n);
 for(auto&H:C0){
  for(int&a:H.a)cin>>a;
  for(B&v:H.q)cin>>v;
  for(int&i:H.l)cin>>i;
  for(int&i:H.s)cin>>i;
  for(int f=0;f<16;f++){
   B y=0;for(int i=0;i<20;i++)if((H.l[i]&f)==f)y|=1u<<i;
   H.cap[f]=y;
  }
 }
 for(int i=0,a,b;i<30;i++){cin>>a>>b;v0[i]=a;K[i]=(1u<<a)|(1u<<b);}
 int nb0;cin>>nb0;vector<int>b0(nb0);for(auto&v:b0)cin>>v;
 for(auto&v:G)cin>>v;for(auto&v:Gi)cin>>v;for(int j=0;j<20;j++)cin>>Sup[j];for(auto&v:J)cin>>v;
 for(auto&v:A)cin>>v;for(auto&v:Z)cin>>v;
 Req[0]=0;for(int j=0;j<14;j++)Req[j]=Sup[j];
 for(int j=0;j<30;j++)if(pc(G[j])==1){
  int d=ft(G[j]);B z=0;for(B x=Gi[j];x;x&=x-1)z|=Sup[ft(x)];
  Req[d]=Sup[d]&~z;
 }
 int m;cin>>m;vector<B>cop(m);for(auto &x:cop)cin>>x;
 L work=0,live=0;
 for(int b:b0){
  int no=0,denseN=0,sqN=0;
  vector<T>Pair;
  for(int i=0;i<30;i++)for(int j=i+1;j<30;j++)Pair.push_back(option((1u<<i)|(1u<<j),b));
  int q=Pair.size();
  vector<vector<int>> E(q);
  for(int i=0;i<q;i++)for(int j=0;j<q;j++)if(!(Pair[i].y&Pair[j].y)&&nb(Pair[i].y|Pair[j].y))E[i].push_back(j);
  vector<T>Big;
  vector<char> sq;
  for(B f:cop){auto p0=option(f,b);if(pc(p0.r)<=6){Big.push_back(p0);sq.push_back(square(f,b));sqN+=sq.back();}}
  cerr<<"b "<<b<<" bigsets "<<Big.size()<<" squares "<<sqN<<"\n";
  for(int id=0;id<n;id++){
   auto&H=C0[id];
   for(unsigned u=0;u<Big.size();u++){
    T p0=Big[u];
    if(pc(p0.r)>H.s[0]+1||(H.s[0]==4&&!sq[u]))continue;
    ++stats[0];
    vector<char>P(q);
    for(int i=0;i<q;i++){
     T r=Pair[i];if(!(r.y&p0.y)&&nb(r.y|p0.y))P[i]=pc(r.r);
    }
    for(int i=0;i<q;i++)if(P[i]&&P[i]<=H.s[1]+1)
     for(int j:E[i])if(P[j]&&P[j]<=H.s[2]+1)
      for(int k:E[j])if(P[k]&&P[k]<=H.s[3]+1){
       T p1=Pair[i],p2=Pair[j],p3=Pair[k];
       if((p1.y&p3.y)||!nb(p1.y|p3.y))continue;
       ++stats[1];
       if(!coflow(p0,p1,p2,p3))continue;
       ++stats[2];
       if(!check(H,b,p0,p1,p2,p3,work))continue;
       ++live;
       cout<<b<<" "<<id<<" "<<p0.y<<" "<<p1.y<<" "<<p2.y<<" "<<p3.y<<"\n";
      }
   }
   if(id%20==0)cerr<<"pass b "<<b<<" chart "<<id<<" counts "<<stats[0]<<" "<<stats[1]<<" "<<stats[2]<<" "<<stats[4]<<" dfs "<<work<<" live "<<live<<"\n";
  }
 }
 cerr<<"DONE one-spare N20 physical counts "<<stats[0]<<" "<<stats[1]<<" "<<stats[2]<<" "<<stats[4]<<" dfs "<<work<<" live "<<live<<"\n";
}
