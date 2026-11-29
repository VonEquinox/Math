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
B potential(B x,B q){
 B t=0;while(t!=x){t=x;B z=0;for(int j=0;j<30;j++)if(!(q>>j&1)){
  if(!(x&P[j]))z|=N[j];if(!(x&N[j]))z|=P[j];}
  x&=~z;
 }
 return cap(x)&q;
}
int wanted[22];
bool match(const vector<int>&L,int w){
 vector<int>Q=L;for(int i=0;i<w;i++)Q.push_back(15);assert(Q.size()==22); reverse(Q.begin(),Q.end());
 int r[22];fill(r,r+22,-1);
 for(int j=0;j<22;j++){
  B see=0;auto find=[&](auto&&find,int u)->bool{for(int j=21;j>=0;j--)if((Q[u]&wanted[j])&&!(see>>j&1)){
    see|=1u<<j;if(r[j]<0||find(find,r[j])){r[j]=u;return true;}}
   return false;};if(!find(find,j))return false;
 }
 return true;
}
int main(){
 setup();for(int j=0;j<30;j++)for(int i=0;i<32;i++)if(AA[j][i]){(AA[j][i]>0?P[j]:N[j])|=1u<<i;rh[i]|=1u<<j;}
 for(int i=0;i<22;i++)wanted[i]=i<9?1:i<15?2:i<21?4:8;
 int n;cin>>n;long long pre=0,test=0,ch=0,left=0;
 for(int z=0;z<n;z++){
  int w,M,e;B T,S,R;cin>>w>>T>>e>>S>>R>>M;vector<B>H0(M);for(B&b:H0)cin>>b;
  int p=__builtin_ctz(T),q=__builtin_ctz(T^(1u<<p));B P0=1u<<p,Q0=1u<<q;
  vector<bool>big;for(B h:H0)big.push_back(raw(h,T)!=0);if(count(big.begin(),big.end(),true)<9-e)continue;++pre;
  B h=ALL30^T,old=0;
  while(h!=old){++ch;old=h;
   B u=potential(S,h|Q0),v=potential(R,h|P0);if(!(u&Q0)||!(v&P0)){h=0;break;}
   h&=u&v;
   vector<array<B,3>>G;
   for(B g:H0){
    B a=potential(g&S,h|Q0),b=potential(g&R,h|P0),d=potential(g,h|T);
    a=(a&Q0)?(a&h):0;b=(b&P0)?(b&h):0;d=((d&T)==T)?(d&h):0;
    G.push_back({a&b,(a|b)&d,a&b&d});
   }
   B loss=0;
   for(B v=h;v;v&=v-1){
    B k=v&(-v);vector<int>L;for(int j=0;j<M;j++)L.push_back((big[j]?1:0)|(G[j][0]&k?2:0)|(G[j][1]&k?4:0)|(G[j][2]&k?8:0));
    ++test;if(!match(L,e))loss|=k;
   }
   h^=loss;
   if(__builtin_popcount(h)<9)break;
  }
  if(__builtin_popcount(h)>=9)++left;
 }
 cerr<<"Independent (9,1,1) exact reverse upper inventories "<<n<<" qualified "<<pre<<" closure passes "<<ch<<" per-edge maximum match decisions "<<test<<" still nine rows "<<left<<"\n";assert(left==0);
}
