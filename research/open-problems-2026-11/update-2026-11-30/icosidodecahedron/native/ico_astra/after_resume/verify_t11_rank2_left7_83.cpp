#include "t11_active_exact.hpp"
#include <array>
#include <unordered_map>
#include <vector>
using namespace std;using U=uint64_t;
B P[30],N[30],H[23],Map[30],N6[30],SR[30],C0[15],rh[32],SM[30],endpt[30];
unordered_map<U,B>Cal;unordered_map<B,bool>flow;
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
B raw(B x,B q){
 B t=0;while(t!=x){t=x;B z=0;for(int j=29;j>=0;j--)if(!(q>>j&1)){
  if(!(x&P[j]))z|=N[j];if(!(x&N[j]))z|=P[j];}
  x&=~z;
 }
 return x&&ranktest(x,q)?x:0;
}
B cap(B h){B x=0;for(B p=h;p;p&=p-1)x|=rh[__builtin_ctz(p)];return x;}
int main(){
 setup();for(int j=0;j<30;j++)for(int i=0;i<32;i++)if(AA[j][i]){(AA[j][i]>0?P[j]:N[j])|=1u<<i;rh[i]|=1u<<j;}
 int n;cin>>n;long long pre=0,long0=0,check=0,left=0;
 for(int j=0;j<n;j++){
  int w,m,r;B f;cin>>w>>f>>r>>m;for(int i=0;i<m;i++)cin>>H[i];
  B A=0,R=~B(0),all=(1u<<m)-1;
  for(int z=0;z<m;z++){if(raw(H[z],f))A|=1u<<z;else R&=H[z];}
  if(__builtin_popcount(A)<8-r)continue;++pre;
  if((cap(R)&f)!=f||__builtin_popcount(cap(R)&~f)<8)continue;++long0;
  for(B q=A;;q=(q-1)&A){
   int k=__builtin_popcount(q);if(k>=8-r&&k<=8){
    B g=R;for(B z=A&~q;z;z&=z-1)g&=H[__builtin_ctz(z)];
    ++check;B S=cap(g);if((S&f)==f&&__builtin_popcount(S&~f)>=8)++left;
   }
   if(!q)break;
  }
 }
 cerr<<"reverse distinct anchored states "<<n<<" enough short label uses "<<pre<<" possible forced-long "<<long0<<" exact short choices "<<check<<" surviving "<<left<<"\n";
 assert(left==0);
}
