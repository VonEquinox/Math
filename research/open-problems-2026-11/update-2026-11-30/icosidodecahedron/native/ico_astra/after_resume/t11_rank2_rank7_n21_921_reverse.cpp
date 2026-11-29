#include "t11_active_exact.hpp"
#include <array>
#include <unordered_map>
#include <set>
using namespace std;using U=uint64_t;
B P[30],N[30],H[21],Q0[21],Map[30],N6[30],SR[30],direct[30];constexpr B ALL20=(1u<<20)-1,ALL21=(1u<<21)-1;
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
long long ca=0,c0=0,c1=0,c2=0,c3=0,c4=0,split=0,fin=0;
struct Choice{int s;B f,d,n;int special;B mid;};
void check(B fA,Choice x,B la,B R,int cLab){
 assert(__builtin_popcount(R)==9);
 B wh=x.s<0?H[cLab]:SR[x.s],ol=x.s<0?Q0[cLab]:SR[x.s],d=fA|x.f;
 if(!dom(wh,d))return;
 ++c3;
 bool any=false;
 for(B p=R;p;p=(p-1)&R)if(__builtin_popcount(p)==3){
  if(x.mid){ B mm=~B(0);for(B z=p|x.mid;z;z&=z-1)mm&=H[__builtin_ctz(z)];
   if(!dom(mm,fA|(1u<<x.s)))continue;
  }
  B v=wh,w=wh;
  for(B t=p;t;t&=t-1)v&=H[__builtin_ctz(t)];
  for(B t=R^p;t;t&=t-1)w&=H[__builtin_ctz(t)];
  if(((v|w)&ol)!=ol)continue;
  v=dom(v,d);w=dom(w,d);if(!v||!w||((v|w)&ol)!=ol)continue;
  ++split;any=true;cout<<x.s<<" "<<x.f<<" "<<fA<<" "<<x.d<<" "<<la<<" "<<R<<" "<<p<<" "<<v<<" "<<w<<" "<<cLab<<"\n";
 }
 fin+=any;
}
void loop(const vector<X>&A,Choice x,bool sa,bool other,int m){
 for(auto y:A){
  B b0=x.f|(x.s<0?0:1u<<x.s);
  if(x.d&y.key||b0&y.f||(x.n|y.node)!=63)continue;
  ++ca;if(!cut(y.f,x.s))continue;++c0;
  bool o=true;
  for(B v=y.key;v;v&=v-1)if(!dom(H[__builtin_ctz(v)],b0)){o=false;break;}
  if(!o)continue;++c1;
  B otherD=y.f|(x.s<0?0:1u<<x.s);
  if(m!=1){ // all required medium shapes are direct true native rays
   int i=__builtin_ctz(x.f),j=__builtin_ctz(x.f^(1u<<i));
   if(!dom(SR[i]&SR[j],otherD))continue;
  }else{
   for(B v=x.mid;v;v&=v-1)if(!dom(H[__builtin_ctz(v)],otherD)){o=false;break;}
   if(!o)continue;
  }
  ++c2;
  B remain=ALL20^(x.d|y.key);if(other)remain|=1u<<20;
  if(x.s>=0){check(y.f,x,y.key,remain,-1);continue;}
  for(B v=remain;v;v&=v-1){int C=__builtin_ctz(v);check(y.f,x,y.key,remain^(1u<<C),C);}
 }
}
int main(){
 setup();for(int j=0;j<30;j++){
  auto[i,k]=K6[j];N6[j]=1u<<i|1u<<k;
  for(int k=0;k<32;k++)if(AA[j][k])(AA[j][k]>0?P[j]:N[j])|=1u<<k;
 }
 for(B&b:Map)cin>>b;for(int j=0;j<20;j++)cin>>H[j];for(int j=0;j<20;j++)cin>>Q0[j];H[20]=~B(0);Q0[20]=0;
 for(B&b:SR)cin>>b;for(B&b:direct)cin>>b;int mode;cin>>mode;assert(mode>=0&&mode<=2);
 vector<Choice> X;
 if(mode==0){
  for(int a=0;a<30;a++)for(int b=a+1;b<30;b++){
   B f=1u<<a|1u<<b;if(!cut(f,-1)||!(direct[a]|direct[b]))continue;
   X.push_back({-1,f,direct[a]|direct[b],nodes(f),(!direct[a]||!direct[b]),0});
  }
 }else if(mode==2){
  for(int s=0;s<30;s++)for(int a=0;a<30;a++)for(int b=a+1;b<30;b++){
   if(a==s||b==s||(!direct[s])+(!direct[a])+(!direct[b])>1)continue;
   B f=1u<<a|1u<<b;if(!cut(f,s))continue;
   X.push_back({s,f,direct[a]|direct[b]|direct[s],nodes(f|1u<<s),(!direct[a]||!direct[b]||!direct[s]),0});
  }
 }else{
  for(int s=0;s<30;s++)for(int b=0;b<30;b++)if(s!=b&&cut(1u<<b,s)){
   B f=1u<<b,c=direct[s];
   // spare already allocated to native s if interior: B uses two base.
   for(B p=0;p<=ALL20;p++)if(!(p&c)){
    int n=__builtin_popcount(p);if(n==2&&((p&Map[b])==Map[b]))X.push_back({s,f,p|c,nodes(f|1u<<s),!!(!c),p});
    if(n==1&&c)X.push_back({s,f,p|c,nodes(f|1u<<s),1,p}); // B uses spare; allow any actual label
   }
  }
 }
 auto A=get(9,9,false),A1=get(8,9,true);if(mode==2){auto B=get(9,8,false),C=get(8,8,true);A.insert(A.end(),B.begin(),B.end());A1.insert(A1.end(),C.begin(),C.end());}
 cerr<<"physical 9,2,1 mode "<<mode<<" partial medium/small intents "<<X.size()<<" short-big "<<A.size()<<" / "<<A1.size()<<"\n";
 for(auto x:X){
  loop(A,x,false,!x.special,mode);
  if(!x.special)loop(A1,x,true,false,mode);
 }
 cerr<<"real 9,2,1 mode "<<mode<<" geometry "<<ca<<" cut "<<c0<<" active big "<<c1<<" active medium "<<c2<<" small "<<c3<<" paired "<<fin<<" placements "<<split<<"\n";
}
