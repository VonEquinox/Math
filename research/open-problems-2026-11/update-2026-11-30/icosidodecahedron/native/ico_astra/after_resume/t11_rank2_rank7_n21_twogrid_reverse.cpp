#include "t11_active_exact.hpp"
#include <array>
#include <unordered_map>
#include <set>
using namespace std;using U=uint64_t;
B P[30],N[30],H[20],Map[30],N6[30];constexpr B ALL20=(1u<<20)-1;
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
B dom(B b,B q){
 U key=(U(b)<<32)|q;auto it=Cal.find(key);if(it!=Cal.end())return it->second;
 B old=0;while(old!=b){old=b;B z=0;for(int j=29;j>=0;j--)if(!(q>>j&1)){
  if(!(b&P[j]))z|=N[j];if(!(b&N[j]))z|=P[j];}
  b&=~z;
 }
 if(!b||!ranktest(b,q))b=0;if(Cal.size()>1000000)Cal.clear();return Cal[key]=b;
}
bool pure(B f){auto it=flow.find(f);if(it!=flow.end())return it->second;return flow[f]=possible_flow(f);}
B cap(B X){B m=0;for(int j=0;j<30;j++)if((X&Map[j])==Map[j])m|=1u<<j;return m;}
B nodes(B f){B h=0;for(B t=f;t;t&=t-1)h|=N6[__builtin_ctz(t)];return h;}
struct X{B key,f,node;int count;};
vector<X> get(int n,int minv,int maxv,bool spare){
 vector<X>R;
 for(B I=0;I<=ALL20;I++)if(__builtin_popcount(I)==n){
  B Icap=cap(I);set<B>C;
  auto put=[&](B v){for(B t=v;t;t=(t-1)&v){int h=__builtin_popcount(t);if(h>=minv&&h<=maxv&&pure(t))C.insert(t);}};
  if(spare){
   // A spare dedicated form can add any one target; a spare shared form
   // duplicates any physical endpoint label, even one held on the other side.
   if(__builtin_popcount(Icap)>=minv-1)for(int j=0;j<30;j++)if(!(Icap>>j&1))put(Icap|(1u<<j));
   for(int j=0;j<14;j++)if(!(I>>j&1))put(cap(I|(1u<<j)));
  }
  put(Icap);
  for(B t:C)R.push_back({I,t,nodes(t),__builtin_popcount(t)});
 }
 return R;
}
int main(){
 setup();for(int j=0;j<30;j++){
  auto[i,k]=K6[j];N6[j]=1u<<i|1u<<k;
  for(int k=0;k<32;k++)if(AA[j][k])(AA[j][k]>0?P[j]:N[j])|=1u<<k;
 }
 for(B&b:Map)cin>>b;for(B&b:H)cin>>b;int a,b,t;cin>>a>>b>>t;
 auto A=get(a-(t==1),11-b,a,t==1),B0=get(b-(t==2),11-a,b,t==2);
 cerr<<"two families physical masks/failure sets "<<a<<" "<<b<<" case "<<t<<" sets "<<A.size()<<" "<<B0.size()<<"\n";
 long long c0=0,c1=0,c2=0,c3=0;
 for(auto x:A)for(auto y:B0){
  if(x.key&y.key||x.f&y.f||x.count+y.count<11||(x.node|y.node)!=63)continue;
  ++c0;B F=x.f|y.f,L=ALL20^(x.key|y.key),h=~B(0);
  if(t==0&&a==b&&x.key>y.key)continue;
  assert(__builtin_popcount(L)==(t==0?8:9));
  for(B q=L;q;q&=q-1)h&=H[__builtin_ctz(q)];
  if(!h)continue;++c1;
  B z=dom(h,F);if(!z)continue;
  bool ok=true;
  for(B q=x.key;q;q&=q-1)if(!dom(H[__builtin_ctz(q)],y.f)){ok=false;break;}
  if(ok)for(B q=y.key;q;q&=q-1)if(!dom(H[__builtin_ctz(q)],x.f)){ok=false;break;}
  if(!ok)continue;++c2;
  ++c3;
  cout<<x.key<<" "<<y.key<<" "<<x.f<<" "<<y.f<<" "<<z<<"\n";
 }
 cerr<<"physical pair "<<c0<<" with nonempty long "<<c1<<" active short "<<c2<<" actual singleton necessary "<<c3<<" rank cache "<<Cal.size()<<"\n";
}
