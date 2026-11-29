#include "t11_active_exact.hpp"
#include <array>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <numeric>
#include <cstdio>
#include <tuple>
using namespace std; using U=uint64_t;using State=array<B,10>;
B PP[30],NN[30],d[10],hi[23],lo[23],F[3],K[23],H0[23],L0[23],Map[30],SR[30];
struct W{array<B,10>f;array<B,23>c,s;};vector<vector<W>> TT;
unordered_map<U,B>C;
#ifdef EULER_REVERSE
bool ranktest(B r,B d){
 int u[32],n=0;for(B w=r;w;w&=w-1)u[n++]=__builtin_ctz(w);
 array<long long,32>L[32]={};int p[32],k=0;
 auto reduce=[&](array<long long,32>&a){
  for(int j=0;j<k;j++){
   int h=p[j];long long q=a[h];if(!q)continue;
   auto ss=L[j][h];std::array<__int128_t,32>t{};
   __int128_t gg=0;
   auto gcd128=[](__int128_t a,__int128_t b){if(a<0)a=-a;if(b<0)b=-b;while(b){auto c=a%b;a=b;b=c;}return a;};
   for(int i=0;i<n;i++){t[i]=(__int128_t)ss*a[i]-(__int128_t)q*L[j][i];gg=gcd128(gg,t[i]);}
   if(!gg){a.fill(0);return -1;}
   assert(gg<=LLONG_MAX);
   for(int i=0;i<n;i++)a[i]=val(t[i],(long long)gg);
  }
  for(int i=0;i<n;i++)if(a[i])return i;
  return -1;
 };
 for(int j=0;j<30;j++)if(!(d>>j&1)){
  array<long long,32>a{};
  for(int i=0;i<n;i++)a[i]=AA[j][u[i]];
  int q=reduce(a);
  if(q>=0){p[k]=q;L[k++]=a;}
 }
 for(int j=0;j<30;j++)if(d>>j&1){
  array<long long,32>a{};
  for(int i=0;i<n;i++)a[i]=AA[j][u[i]];
  if(reduce(a)<0)return false;
 }
 return true;
}
B dom(B b,B q){
 U v=(U(b)<<32)|q; auto it=C.find(v); if(it!=C.end())return it->second;
 B t=0;while(t!=b){t=b;B z=0;for(int j=29;j>=0;--j)if(!(q>>j&1)){if(!(b&PP[j]))z|=NN[j];if(!(b&NN[j]))z|=PP[j];}b&=~z;}
 if(b&&!ranktest(b,q))b=0;
 if(C.size()>2000000)C.clear();return C[v]=b;
}
#else
B dom(B b,B q){
 U v=(U(b)<<32)|q;auto it=C.find(v);if(it!=C.end())return it->second;
 B t=0;while(t!=b){t=b;for(B z=ALL30^q;z;z&=z-1){int j=__builtin_ctz(z);if(!(b&PP[j]))b&=~NN[j];if(!(b&NN[j]))b&=~PP[j];}}
 if(!b||!active(b,q))b=0;
 if(C.size()>2000000)C.clear();return C[v]=b;
}
#endif
long long nodes=0,matchtrue=0,halltrue=0,globalnodes=0;
B ALLN,ALLW;int n0,nsh,bs;
int exmode=0;long long limGlobal=50000;int cut=0;
B dom0[23];
bool check_los(const W&w,const State&r,B active_pair,const array<int,23>&mp){
 for(B u=active_pair;u;u&=u-1){int g=__builtin_ctz(u);B b=0;for(B v=w.c[mp[g]];v;v&=v-1)b|=r[__builtin_ctz(v)];if((b&lo[g])!=lo[g])return false;}
 return true;
}
bool interv(const W&w,int i,int g,const State&r,State&z){
 z=r;B a=0;
 for(B u=w.c[i];u;u&=u-1){int s=__builtin_ctz(u);z[s]=dom(r[s]&hi[g],d[s]);if(!z[s])return false;a|=z[s];}
 return (a&lo[g])==lo[g];
}
bool hall(const W&w,const State&r,B dest,B unused){
 B adj[23]={};State q;
 for(B t=dest;t;t&=t-1){int j=__builtin_ctz(t);
  for(B a=unused&dom0[j];a;a&=a-1){int i=__builtin_ctz(a);if(interv(w,i,j,r,q))adj[j]|=1u<<i;}
  if(!adj[j])return false;
 }
 int ma[22],jj[23],end=0;fill(ma,ma+22,-1);
 for(B t=dest;t;t&=t-1)jj[end++]=__builtin_ctz(t);
 sort(jj,jj+end,[&](int a,int b){return __builtin_popcount(adj[a])<__builtin_popcount(adj[b]);});
 for(int k=0;k<end;k++){
  B use=0;auto dfs=[&](auto&&dfs,int g)->bool{for(B z=adj[g]&~use;z;z&=z-1){int i=__builtin_ctz(z);if(use>>i&1)continue;use|=1u<<i;if(ma[i]<0||dfs(dfs,ma[i])){ma[i]=g;return true;}}return false;};
  if(!dfs(dfs,jj[k]))return false;
 }
 return true;
}
#ifdef EULER_REVERSE
bool rec(const W&w,const State&r,B marked,B unused,B used,B open0,const array<int,23>&M){
 ++nodes;
 if(!marked){if(hall(w,r,open0,unused)){++halltrue;return true;}return false;}
 // Fixed decreasing order of compulsory physical forms, not MRV.
 int g=31-__builtin_clz(marked); State q;
 for(B z=unused&dom0[g];z;z&=z-1){
  int i=__builtin_ctz(z);
  if(!interv(w,i,g,r,q)||!check_los(w,q,used,M))continue;
  auto M0=M;M0[g]=i;
  if(rec(w,q,marked^(1u<<g),unused^(1u<<i),used|(1u<<g),open0^(1u<<g),M0))return true;
 }
 return false;
}
#else
bool rec(const W&w,const State&r,B marked,B unused,B used,B open0,const array<int,23>&M){
 ++nodes;
 B open=marked;
 if(!open){
  if(!hall(w,r,open0,unused))return false;
  if(!exmode){++halltrue;return true;}
  if(!open0){++matchtrue;return true;}
  if(++globalnodes>limGlobal){++cut;return true;}
  open=open0;
 }
 B best=0;int m=23,j0=-1;State q;
 for(B t=open;t;t&=t-1){int g=__builtin_ctz(t);B z=0;
  for(B u=unused&dom0[g];u;u&=u-1){int i=__builtin_ctz(u);if(interv(w,i,g,r,q)&&check_los(w,q,used,M))z|=1u<<i;}
  int n=__builtin_popcount(z);if(n<m){best=z;m=n;j0=g;if(!n)return false;}
 }
 assert(j0>=0);
 for(B z=best;z;z&=z-1){int i=__builtin_ctz(z);bool ch=interv(w,i,j0,r,q);assert(ch);auto M0=M;M0[j0]=i;
  if(rec(w,q,marked&~(1u<<j0),unused^(1u<<i),used|(1u<<j0),open0^(1u<<j0),M0))return true;
 }
 return false;
}
#endif
struct CF{ B m,nd; int s; }; vector<CF>physical;
struct Group{B F,N,Q;int s;};
struct Scope{B A[8];int upper[3];};vector<Scope>SC;
long long phys=0,matches=0,ctest=0,cleaf=0;
inline B qone(B a,B rb,int h=-1){B u=0;for(B v=a;v;v&=v-1){int j=__builtin_ctz(v);if(j!=h)u|=Map[j];}return u&~rb;}
void prep(B a,B b,B c){for(int j=0;j<=n0;j++)K[j]=((a>>j)&1)|(((b>>j)&1)<<1)|(((c>>j)&1)<<2);}
bool coarse(const Scope&l, B a,B b,B c){
 B P[8]={0,a&~(b|c),b&~(a|c),a&b&~c,c&~(a|b),a&c&~b,b&c&~a,a&b&c};
 B U[8]={};int used=0;int nu[8];
 for(int i=1;i<8;i++)if((nu[i]=__builtin_popcount(P[i]))>0){
  U[i]=l.A[i];if(__builtin_popcount(U[i])<nu[i])return false;used|=1<<i;
 }
 for(int i=used;i;i=(i-1)&used){
  int q=0;B r=0;for(int j=i;j;j&=j-1){int h=__builtin_ctz(j);q+=nu[h];r|=U[h];}if(__builtin_popcount(r)<q)return false;
 }
 return true;
}
struct Situation{B a,b,c;int kind,p;};
int main(int argc,char**argv){
 if(argc>1)exmode=stoi(argv[1]);if(argc>2)limGlobal=stoll(argv[2]);
 setup();for(int j=0;j<30;j++)for(int k=0;k<32;k++)if(AA[j][k])(AA[j][k]>0?PP[j]:NN[j])|=1u<<k;
 cin>>n0>>nsh;ALLN=(1u<<n0)-1;ALLW=(1u<<(n0+1))-1;
 int nr,nf;cin>>nr;vector<int>roots(nr);for(int&x:roots)cin>>x;cin>>nf;
 for(int i=0;i<nf;i++){
  B p,N=0;cin>>p;
  for(B q=p;q;q&=q-1){auto [a,b]=K6[__builtin_ctz(q)];N|=(1u<<a)|(1u<<b);}physical.push_back({p,N,__builtin_popcount(p)});
 }
 for(int j=0;j<n0;j++){cin>>H0[j];hi[j]=H0[j];}for(int j=0;j<n0;j++){cin>>L0[j];lo[j]=L0[j];}
 for(B&u:Map)cin>>u;for(B&u:SR)cin>>u;
 vector<B>bc(nr);for(B&b:bc)cin>>b;
 int n;cin>>n;TT.resize(n);SC.resize(n);
 for(int s0=0;s0<n;s0++){
  auto&l=SC[s0];int last=0;
  for(int p=1;p<8;p++){
   int f;cin>>f;
   for(int r=0;r<f;r++){for(int q=p;q;q=(q-1)&p)l.A[q]|=1u<<last;last++;}
  }
  assert(last<=n0);
  for(int i=0;i<3;i++)l.upper[i]=__builtin_popcount(l.A[1<<i]);
  auto&V=TT[s0];int k;cin>>k;V.resize(k);for(auto&w:V){for(B&f:w.f)cin>>f;for(int i=0;i<n0;i++){cin>>w.c[i];B s=0;for(B a=w.c[i];a;a&=a-1)s|=w.f[__builtin_ctz(a)];w.s[i]=7^s;}}
 }
 assert(cin);
 int mx=argc>3?stoi(argv[3]):n;
 for(int root=0;root<nr;root++){
  bs=roots[root];B rb=1u<<bs;
  for(int z=0;z<n&&z<mx;z++){
   auto&l=SC[z];auto&V=TT[z];vector<Group>G[3];
   for(auto [f,nd,k]:physical){B u=qone(f,rb);
    for(int m=0;m<3;m++){
     int h=l.upper[m]; if(k>h&&!(k==5&&h==4))continue;
     if(k==5&&h==4&&__builtin_popcount(f&bc[root])<3)continue;
     if(__builtin_popcount(u)>h+2)continue;
     G[m].push_back({f,nd,u,k});
    }
   }
   for(auto x:G[0])for(auto y:G[1])if(!(x.F&y.F))for(auto r:G[2]){
    if(x.s+y.s+r.s<11||(x.F|y.F)&r.F||(x.N|y.N|r.N)!=63)continue;
    ++phys;
    F[0]=x.F;F[1]=y.F;F[2]=r.F;B q[3]={x.Q,y.Q,r.Q};
    vector<Situation> A;
    if(coarse(l,q[0],q[1],q[2])){
     A.push_back({q[0],q[1],q[2],0,0});
     for(int j=0;j<30;j++)if(__builtin_popcount(Map[j])==1&& !((F[0]|F[1]|F[2])>>j&1))A.push_back({q[0],q[1],q[2],3,j});
    }
    for(int g=0;g<3;g++)for(B v=F[g];v;v&=v-1){
     int j=__builtin_ctz(v); B u[3]={q[0],q[1],q[2]};bool isInner=__builtin_popcount(Map[j])==2;
     if(isInner)u[g]=qone(F[g],rb,j);
     u[g]|=1u<<n0;
     if(coarse(l,u[0],u[1],u[2]))A.push_back({u[0],u[1],u[2],isInner?2:3,j});
    }
    B physShare=((1u<<nsh)-1)&~rb;
    for(B v=(q[0]&q[1]|q[0]&q[2]|q[1]&q[2])&physShare;v;v&=v-1){
     int j=__builtin_ctz(v);B h=0;for(int i=0;i<3;i++)if(q[i]>>j&1)h|=1<<i;
     for(B a=(h-1)&h;a;a=(a-1)&h)if(a&(h&-h)){
      B u[3]={q[0],q[1],q[2]};for(int i=0;i<3;i++)if((h^a)>>i&1)u[i]=(u[i]&~(1u<<j))|(1u<<n0);
      if(coarse(l,u[0],u[1],u[2]))A.push_back({u[0],u[1],u[2],1,j});
     }
    }
    if(A.empty())continue;
    vector<State>Ds(V.size());
    for(int i=0;i<(int)V.size();i++){
     auto&w=V[i];bool ok=true;
     for(int j=0;j<10;j++){d[j]=0;for(int k=0;k<3;k++)if(w.f[j]>>k&1)d[j]|=F[k];if(!(Ds[i][j]=dom(~B(0),d[j]))){ok=false;break;}}
     if(!ok)Ds[i][0]=0;
    }
    for(auto Q:A){
     // Demand masks depend on each signed table, not on the target shape.
     ++cleaf;
     B b=1u<<bs; prep(Q.a,Q.b,Q.c);
     hi[n0]=~B(0); lo[n0]=0;int loos=-1;
     if(Q.kind==1){hi[n0]=hi[Q.p];lo[n0]=lo[Q.p];}
     if(Q.kind==2)hi[n0]=SR[Q.p];
     if(Q.kind==3){loos=__builtin_ctz(Map[Q.p]);assert(loos>=nsh);lo[loos]=0;hi[n0]=SR[Q.p];}
     B marked=Q.a|Q.b|Q.c;assert(!(marked&b));array<int,23>M{};
     for(int i=0;i<(int)V.size();i++)if(Ds[i][0]){
      ++ctest;auto&w=V[i];for(int j=0;j<10;j++){d[j]=0;for(int k=0;k<3;k++)if(w.f[j]>>k&1)d[j]|=F[k];}
      for(int g=0;g<=n0;g++){dom0[g]=0;for(int j=0;j<n0;j++)if((w.s[j]&K[g])==K[g])dom0[g]|=1u<<j;}
      globalnodes=0;if(rec(w,Ds[i],marked,ALLN,0,ALLW^b,M)){
       ++matches;cout<<root<<" "<<z<<" "<<F[0]<<" "<<F[1]<<" "<<F[2]<<" "<<Q.kind<<" "<<Q.p<<" "<<i<<"\n";
       break;
      }
     }
     if(loos>=0)lo[loos]=L0[loos];
    }
   }
   cerr<<"W"<<n0<<" ONE SPARE root="<<root<<" group="<<z<<"/"<<n<<" F tuples "<<phys<<" all physical options "<<cleaf<<" exact tried "<<ctest<<" visits "<<nodes<<" remaining "<<matches<<" cuts "<<cut<<"\n";
  }
 }
 cerr<<"W"<<n0<<" N="<<n0<<" roots "<<nr<<" / "<<n<<" sign-scope partitions "<<phys<<" F tuples "<<cleaf<<" options "<<ctest<<" exact "<<nodes<<" nodes "<<matches<<" leaves CUT "<<cut<<"\n";
}
