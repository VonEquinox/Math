#include "t11_active_exact.hpp"
#include <array>
#include <unordered_map>
#include <numeric>
using namespace std;using U=uint64_t;
B P[30],N[30],HI[21],LO[21],da,db,de;constexpr B ALL21=(1u<<21)-1;
unordered_map<U,B>Cal;long long cs=0,c1=0,c2=0,c3=0,cp=0,cn=0,cl=0;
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
 U key=(U(b)<<32)|q;auto it=Cal.find(key);if(it!=Cal.end())return it->second;
 B old=0;while(old!=b){old=b;B z=0;for(int j=29;j>=0;j--)if(!(q>>j&1)){
  if(!(b&P[j]))z|=N[j];if(!(b&N[j]))z|=P[j];}
  b&=~z;
 }
 if(!b||!ranktest(b,q))b=0;if(Cal.size()>1000000)Cal.clear();return Cal[key]=b;
}
struct C{array<int,6> p;array<B,5> r;};
vector<C> tables(B S,B F){
 vector<C>Q;array<int,6>R;int n=0;for(B u=S;u;u&=u-1)R[n++]=__builtin_ctz(u);assert(n==6);
 do{
  // quotient row swapping and arbitrary majority-column permutation; both
  // operations preserve this rank-two signed grid.
  // No raw paired-row/perpendicular-column quotient in this replay.
  C X;X.p=R;bool ok=true;for(int i=0;i<2;i++)if(!(X.r[i]=dom(HI[R[3*i]]&HI[R[3*i+1]]&HI[R[3*i+2]],F))){ok=false;break;}
  if(!ok)continue;
  for(int j=0;j<3;j++)if(!(X.r[j+2]=dom(HI[R[j]]&HI[R[j+3]],F))){ok=false;break;}
  if(!ok)continue;
  for(int j=0;j<6;j++)if(((X.r[j/3]|X.r[2+j%3])&LO[R[j]])!=LO[R[j]]){ok=false;break;}
  if(ok)Q.push_back(X);
 }while(next_permutation(R.begin(),R.end()));
 return Q;
}
using State=array<B,7>;
bool lo_check(const C &v,const State&R,int q){
 for(int j=0;j<6;j++)if(((v.r[j/3]|R[q+j%3])&LO[v.p[j]])!=LO[v.p[j]])return false;
 return true;
}
bool possible(const State&R,int p,int k,State&Z){
 // An optional spare (index20) never imposes guessed positives on a long shape.
 Z=R;int i=k/3,j=k%3+3;
 Z[i]=dom(R[i]&HI[p],db);Z[j]=dom(R[j]&HI[p],da);Z[6]=dom(R[6]&HI[p],de);
 return Z[i]&&Z[j]&&Z[6]&&(((Z[i]|Z[j]|Z[6])&LO[p])==LO[p]);
}
bool hall(const vector<B>&Q){
 int pair[9];fill(pair,pair+9,-1);
 for(int j=0;j<(int)Q.size();j++){
  B hit=0;auto dfs=[&](auto&&dfs,int i)->bool{for(B q=Q[i];q;q&=q-1){int k=__builtin_ctz(q);if(hit>>k&1)continue;hit|=1u<<k;if(pair[k]<0||dfs(dfs,pair[k])){pair[k]=i;return true;}}return false;};if(!dfs(dfs,j))return false;
 }
 return true;
}
bool rec(const C&X,const C&Y,const State&R,B J,B used,array<int,9>&M,int mode){
 ++cn;if(!J){++cl;return true;}
 vector<B> Q;int n=10,k0=-1;B m0=0;State Z;
 for(B q=J;q;q&=q-1){
  int j=__builtin_ctz(q);B v=0;
  for(B w=511^used;w;w&=w-1){
   int k=__builtin_ctz(w);if(!possible(R,j,k,Z)||!lo_check(X,Z,0)||!lo_check(Y,Z,3))continue;
   bool ok=true;for(B u=used;u;u&=u-1){int s=__builtin_ctz(u);B a=Z[s/3]|Z[3+s%3]|Z[6];if((a&LO[M[s]])!=LO[M[s]]){ok=false;break;}}
   if(ok)v|=1u<<k;
  }
  if(!v)return false;
  Q.push_back(v);
  if(__builtin_popcount(v)<n){n=__builtin_popcount(v);k0=j;m0=v;}
 }
 if(!hall(Q))return false;
 if(!mode)return true;
 for(B u=m0;u;u&=u-1){
  int j=__builtin_ctz(u);bool ok=possible(R,k0,j,Z);assert(ok);M[j]=k0;if(rec(X,Y,Z,J^(1u<<k0),used|(1u<<j),M,mode))return true;
 }
 return false;
}
int main(int argc,char**argv){
 setup();for(int j=0;j<30;j++)for(int k=0;k<32;k++)if(AA[j][k])(AA[j][k]>0?P[j]:N[j])|=1u<<k;
 for(int j=0;j<20;j++){cin>>HI[j];LO[j]=j<14?HI[j]:0;}HI[20]=~B(0);LO[20]=0;
 int m,mode=argc>1?stoi(argv[1]):1;cin>>m;
 for(int i=0;i<m;i++){
  int t;B A,B0,f,g,e;cin>>t>>A>>B0>>f>>g>>e;
  da=f;db=g;de=f|g; if(t==1)A|=1u<<20;
  B J=ALL21^(A|B0);assert(__builtin_popcount(J)==9);
  auto X=tables(A,g),Y=tables(B0,f);if(!X.empty())++c1;if(!Y.empty())++c2;if(!X.empty()&&!Y.empty())++c3;
  bool ok=false;
  for(auto&x:X){
   for(auto&y:Y){
    State R={x.r[2],x.r[3],x.r[4],y.r[2],y.r[3],y.r[4],e};
    array<int,9>M; M.fill(-1);++cp;
    if(rec(x,y,R,J,0,M,mode)){ok=true;break;}
   }
   if(ok)break;
  }
  if(ok){++cs;cout<<t<<" "<<A<<" "<<B0<<" "<<f<<" "<<g<<" "<<e<<"\n";}
 }
 cerr<<"joint 6,6 short tables n="<<m<<" one "<<c1<<" "<<c2<<" both "<<c3<<" starts "<<cp<<" nodes "<<cn<<" leaves "<<cl<<" survivors "<<cs<<"\n";
}
