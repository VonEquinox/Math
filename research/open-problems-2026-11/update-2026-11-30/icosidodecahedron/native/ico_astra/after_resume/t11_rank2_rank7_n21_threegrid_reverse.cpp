#include "t11_active_exact.hpp"
#include <array>
#include <unordered_map>
#include <set>
using namespace std;using U=uint64_t;
B P[30],N[30],H[21],Map[30],N6[30],SR[30];constexpr B ALL20=(1u<<20)-1,ALL21=(1u<<21)-1;
unordered_map<U,B>Cal;unordered_map<U,bool>flow;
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
bool cut(B f,int s){U key=(U(f)<<32)|s;auto it=flow.find(key);if(it!=flow.end())return it->second;return flow[key]=possible_flow(f,s);}
B possible(B X){B m=0;for(int j=0;j<30;j++)if((X&Map[j])==Map[j])m|=1u<<j;return m;}
B nodes(B f){B h=0;for(B t=f;t;t&=t-1)h|=N6[__builtin_ctz(t)];return h;}
struct X{B key,f,node;};
vector<X> get(int n,int a,bool spare){
 vector<X>R;
 for(B I=0;I<=ALL20;I++)if(__builtin_popcount(I)==n){
  B m=possible(I);set<B>C;
  auto put=[&](B v){if(__builtin_popcount(v)<a)return;for(B t=v;t;t=(t-1)&v)if(__builtin_popcount(t)==a)C.insert(t);};
  if(spare){
   if(__builtin_popcount(m)>=a-1)for(int j=0;j<30;j++)if(!(m>>j&1))put(m|(1u<<j));
   for(int j=0;j<14;j++)if(!(I>>j&1))put(possible(I|(1u<<j)));
  }
  put(m);
  for(B t:C)R.push_back({I,t,nodes(t)});
 }
 return R;
}
long long c0=0,c1=0,c2=0,c3=0,c4=0,split=0,fin=0;
struct Anch{int s;B f,d,n;int special;};
int main(){
 setup();for(int j=0;j<30;j++){
  auto[i,k]=K6[j];N6[j]=1u<<i|1u<<k;
  for(int k=0;k<32;k++)if(AA[j][k])(AA[j][k]>0?P[j]:N[j])|=1u<<k;
 }
 for(B&b:Map)cin>>b;for(int j=0;j<20;j++)cin>>H[j];H[20]=~B(0);for(B&r:SR)cin>>r;
 int a,b,h,n;cin>>a>>b>>h>>n;vector<Anch> F;
 for(int i=0;i<n;i++){
  Anch x;cin>>x.s>>x.f>>x.d>>x.special;x.n=nodes(x.f|(1u<<x.s));if(cut(x.f,x.s))F.push_back(x);
 }
 int l=21-a-b-1;assert(l==10);
 auto A=get(a,a,false),A1=get(a-1,a,true);
 cerr<<"true anchors cut-valid "<<F.size()<<"/"<<n<<" physical large short type full "<<A.size()<<" spare "<<A1.size()<<"\n";
 for(auto x:F)for(int k=0;k<2;k++){
  if(k&&x.special)continue;
  int t=x.special?2:k;
  for(auto y:(k?A1:A)){
   B f=x.f|(1u<<x.s);
   if(x.d&y.key||f&y.f||(x.n|y.node)!=63)continue;
   ++c0;
   if(!cut(y.f,x.s))continue;++c1;
   bool ok=true;
   for(B v=y.key;v;v&=v-1)if(!dom(H[__builtin_ctz(v)],f)){ok=false;break;}
   if(!ok)continue;++c2;
   for(B v=x.f;v;v&=v-1)if(!dom(SR[__builtin_ctz(v)],y.f|(1u<<x.s))){ok=false;break;}
   if(!ok)continue;
   if(b==2){int j=__builtin_ctz(x.f),i=__builtin_ctz(x.f^(1u<<j));if(!dom(SR[i]&SR[j],y.f|(1u<<x.s)))continue;}
   ++c3;
   B J=ALL20^(x.d|y.key);if(!t)J|=1u<<20;assert(__builtin_popcount(J)==l);
   B g=y.f|x.f;
   if(!dom(SR[x.s],g))continue;++c4;
   bool d=false;
   for(B p=J;p;p=(p-1)&J)if(__builtin_popcount(p)==h){
    B i=SR[x.s],j=i;
    for(B u=p;u;u&=u-1)i&=H[__builtin_ctz(u)];
    for(B u=J^p;u;u&=u-1)j&=H[__builtin_ctz(u)];
    if((i|j)!=SR[x.s])continue;
    i=dom(i,g);j=dom(j,g);
    if(!i||!j||(i|j)!=SR[x.s])continue;
    ++split;d=true;cout<<t<<" "<<x.s<<" "<<x.f<<" "<<y.f<<" "<<x.d<<" "<<y.key<<" "<<p<<" "<<i<<" "<<j<<"\n";
   }
   fin+=d;
  }
 }
 cerr<<"case actual labels "<<a<<","<<b<<",1 geometry "<<c0<<" real K6 "<<c1<<" active large "<<c2<<" med "<<c3<<" small "<<c4<<" paired raw long with true single support "<<fin<<" placements "<<split<<"\n";
}
