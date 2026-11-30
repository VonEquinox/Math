#include <iostream>
#include <vector>
#include <array>
#include <algorithm>
#include <map>
#include <unordered_map>
#include <set>
#include <cassert>
#include <numeric>
#include <cstdint>
using namespace std;using B=uint32_t;
int pc(B x){return __builtin_popcount(x);}int fst(B x){return __builtin_ctz(x);}
struct Ch{int N,id,s[4],k[4],a[10],cap[31];B sup[31],ok[16];};
struct Opt{B m,nodes,av;int k,e;uint64_t comp{},bridge{};};
B K[30],G[30],Gi[30],Ap[30],An[30],Cols[30],Inv[30];int U[30];
int N,d,w,idx,n0,ne;B Jdense=0;const B FULL=(1u<<30)-1;
B flood(B m,int a){B x=1u<<a,t=0;while(t!=x){t=x;for(B y=m;y;y&=y-1)if(K[fst(y)]&t)x|=K[fst(y)];}return x;}
bool pure(B x){for(B y=x;y;y&=y-1){int a=fst(y);if(K[a]&~flood(x^(1u<<a),U[a]))return false;}return true;}
bool square(B u,int b){
 B z=1u<<b;
 for(B L=u;L;L&=L-1){
  int p=fst(L);if(pc(G[p])!=2||!(G[p]&z))continue;B x=G[p]^z;
  for(B R=L&(L-1);R;R&=R-1){
   int q=fst(R);if(pc(G[q])!=2||!(G[q]&z)||G[p]==G[q])continue;B y=G[q]^z;
   B T=u^((1u<<p)|(1u<<q));
   for(B A=T;A;A&=A-1){
    int r=fst(A);if(pc(G[r])!=2||!(G[r]&x)||(G[r]&z))continue;B v=G[r]^x;
    if(!v||v==y)continue;
    for(B C=T^(1u<<r);C;C&=C-1){
     int s=fst(C);if(G[s]!=(v|y))continue;
     B off=T^((1u<<r)|(1u<<s));
     if(!off||(Gi[fst(off)]&z))return true;
    }
   }
  }
 }
 return false;
}
int need(B f,int b,int s){
 B U=0,H=0;
 for(B x=f;x;x&=x-1){int j=fst(x);U|=G[j];if(pc(G[j])==2)H|=1u<<j;}
 int save=pc(U&~(1u<<b))-s;
 if(save<=0)return 0;
 if(save>d)return d+1;
 int costs[25],n=0;
 while(H){
  B e=H&-H,Q=G[fst(e)],old=0;
  while(old!=Q){old=Q;for(B x=H;x;x&=x-1)if(G[fst(x)]&old){e|=x&-x;Q|=G[fst(x)];}}
  H^=e;
  if(!(Q>>b&1)&&pc(Q)==pc(e)+1)costs[n++]=pc(e);
 }
 if(n<save)return d+1;sort(costs,costs+n);
 return min(d+1,accumulate(costs,costs+save,0));
}
void append_subsets(vector<B>&Z,B a,B extra,int need){
 if(!need)return;
 for(;a;a&=a-1){
  B b=a&-a,e=extra|b;Z.push_back(e);
  append_subsets(Z,a^b,e,need-1);
 }
}
B trim(B x,B d){
 B y=x^1;while(x!=y){y=x;for(B q=FULL^d;q;q&=q-1){int j=fst(q);if(!(x&Ap[j]))x&=~An[j];if(!(x&An[j]))x&=~Ap[j];}}
 for(B q=d;q;q&=q-1){int j=fst(q);if(!(x&(Ap[j]|An[j])))return 0;}
 return x;
}
bool augment(int r,const vector<B>&C,int*p,B&seen){
 for(B x=C[r]&~seen;x;x&=x-1){
  int j=fst(x);if(seen>>j&1)continue;seen|=1u<<j;
  if(p[j]<0||augment(p[j],C,p,seen)){p[j]=r;return true;}
 }
 return false;
}
bool match(const vector<B>&C){
 if(C.size()>unsigned(N))return false;
 int p[31];fill(p,p+N,-1);
 vector<int> I(C.size());for(unsigned i=0;i<I.size();i++)I[i]=i;
 sort(I.begin(),I.end(),[&](int a,int b){return pc(C[a])<pc(C[b]);});
 for(int j:I){B seen=0;if(!augment(j,C,p,seen))return false;}
 return true;
}
vector<vector<int>> parts[16];
void buildparts(int M,int j,vector<int>&A,vector<vector<int>>&C){
 if(!M){if(!A.empty())C.push_back(A);return;}
 int e=fst(M);B r=1u<<e;B V=M^r;
 for(B b=V;;b=(b-1)&V){
  A.push_back(r|b);buildparts(V^b,j+1,A,C);A.pop_back();if(!b)break;
 }
}
bool search(const vector<vector<vector<B>>>&P, int z, int spare,vector<B>&M){
 if(z==(int)P.size())return match(M);
 // If partial bipartite constraints already impossible, future can't help.
 if(!match(M))return false;
 for(const auto&a:P[z]){
  int r=a.size()-1;if(r>spare)continue;
  for(B d:a)M.push_back(d);
  if(search(P,z+1,spare-r,M))return true;
  M.resize(M.size()-a.size());
 }
 return false;
}
long long cct=0,live=0;map<pair<int,int>,long long>CC,SS;
struct Role{B s,p,q;}; // allowed rows, required positive rows, eligible circuits
long long visit=0,matchings=0;
bool couple(const Ch&h,const vector<Role>&R,array<B,10> const&U,const array<B,10>&nzero,B picked,B todo){
 ++visit;
 if(!todo)return true;
 int small=N+1,rr=-1;B opts=0;
 for(B z=todo;z;z&=z-1){
  int i=fst(z);B m=0;
  for(B q=R[i].q&~picked;q;q&=q-1){
   int c=fst(q);B cov=0;bool ok=true;
   for(B u=h.sup[c];u;u&=u-1){
    int k=fst(u);auto a=trim(U[k]&R[i].s,nzero[k]);
    if(!a){ok=false;break;}
    cov|=a;
   }
   if(ok&&!(R[i].p&~cov))m|=1u<<c;
  }
  int n=pc(m);if(!n)return false;
  if(n<small){small=n;rr=i;opts=m;}
 }
 for(B z=opts;z;z&=z-1){
  int c=fst(z);auto V=U;
  for(B u=h.sup[c];u;u&=u-1){int j=fst(u);V[j]=trim(V[j]&R[rr].s,nzero[j]);}
  if(couple(h,R,V,nzero,picked|(z&-z),todo^(1u<<rr)))return true;
 }
 return false;
}
bool partition(const Ch&h,const vector<vector<vector<Role>>>&G0,int t,int d,vector<Role>&R,array<B,10> const&U,const array<B,10>&nz){
 vector<B>J;for(auto e:R)J.push_back(e.q);
 if(!match(J))return false;
 if(t==(int)G0.size()){
   ++matchings;return couple(h,R,U,nz,0,(1u<<R.size())-1);
 }
 for(const auto&S:G0[t]){
  int e=int(S.size())-1;
  if(e>d)continue;
  for(auto r:S)R.push_back(r);
  if(partition(h,G0,t+1,d-e,R,U,nz))return true;
  R.resize(R.size()-S.size());
 }
 return false;
}
bool testmain(const Ch&h,int b,const array<Opt,4>&V,B Fin,const array<B,10>&U0){
 array<B,10> nz{};
 for(int i=0;i<10;i++)for(int k=0;k<4;k++)if(!(h.a[i]>>k&1))nz[i]|=V[k].m;
 auto make=[&](B s,B must,int f)->Role{
  B can=0;
  for(B k=h.ok[f];k;k&=k-1){
   int c=fst(k);B cov=0;bool ok=true;
   for(B u=h.sup[c];u;u&=u-1){
    int j=fst(u);B r=trim(U0[j]&s,nz[j]);if(!r){ok=false;break;}cov|=r;
   }
   if(ok&&!(must&~cov))can|=1u<<c;
  }
  return {s,must,can};
 };
 vector<B> X{0};append_subsets(X,Fin,0,d);
 for(B e:X){
  int f[30]={};vector<Role>R;
  bool ok=true;
  for(int i=0;i<4&&ok;i++)for(B z=V[i].m;z;z&=z-1){
   int j=fst(z);
   if(e>>j&1){
    Role a=make(Cols[j],0,1<<i);
    if(!a.q){ok=false;break;}R.push_back(a);
   }else for(B x=G[j];x;x&=x-1)f[fst(x)]|=1<<i;
  }
  if(!ok)continue;
  int spare=d-pc(e);vector<vector<vector<Role>>> G0;
  for(int j=0;j<n0;j++)if(j!=b){
   B s=Inv[j],must=j<ne?s:0;
   if(j>=ne||!spare||pc(f[j])<=1){
    Role a=make(s,must,f[j]);if(!a.q){ok=false;break;}R.push_back(a);
   }else{
    vector<vector<Role>> O;
    for(const auto &p:parts[f[j]]){
     if(p.size()>size_t(spare+1))continue;
     vector<Role> Z;
     for(int g:p){Role a=make(s,must,g);if(!a.q)break;Z.push_back(a);}
     if(Z.size()==p.size())O.push_back(Z);
    }
    if(O.empty()){ok=false;break;}G0.push_back(O);
   }
  }
  if(ok&&partition(h,G0,0,spare,R,U0,nz))return true;
 }
 return false;
}

using W=uint64_t;
struct Prof{W comp,bridge;};
map<B,Prof> pro;
struct MaskBasis{
 array<array<long long,6>,6> b{};
 void push(B p){
  array<long long,6>x{};for(int i=0;i<6;i++)x[i]=p>>i&1;
  for(int i=0;i<6;i++)if(x[i]){
   if(!b[i][i]){b[i]=x;return;}
   for(int k=i+1;k<6;k++)x[k]=x[k]*b[i][i]-b[i][k]*x[i];
   x[i]=0;
   long long d=0;
   for(int k=i+1;k<6;k++)d=std::gcd(d,x[k]);
   if(d>1)for(int k=i+1;k<6;k++)x[k]/=d;
  }
 }
 bool has(B p){
  array<long long,6>x{};for(int i=0;i<6;i++)x[i]=p>>i&1;
  for(int i=0;i<6;i++)if(x[i]){
   if(!b[i][i])return false;
   for(int k=i+1;k<6;k++)x[k]=x[k]*b[i][i]-b[i][k]*x[i];
   x[i]=0;
   long long d=0;
   for(int k=i+1;k<6;k++)d=std::gcd(d,x[k]);
   if(d>1)for(int k=i+1;k<6;k++)x[k]/=d;
  }return true;
 }
};
Prof profile(B q){
 W s=0,t=0;B left=63;
 while(left){int v=fst(left);B g=flood(q,v);s|=1ull<<g;left&=~g;}
 for(B x=q;x;x&=x-1){int j=fst(x);B g=flood(q^(1u<<j),U[j]);if(K[j]&~g)t|=1ull<<g;}
 return {s,t};
}
struct HH{
 size_t operator()(pair<W,W> p)const{
  return (p.first^(p.first>>29))*(0x9e3779b97f4a7c15ull)^((p.second^(p.second>>31))*0xc2b2ae3d27d4eb4full);
 }
};
unordered_map<pair<W,W>,bool,HH> memo;
bool commonpq(W p,W q){
 if(!q)return true;
 auto j=memo.find({p,q});if(j!=memo.end())return j->second;
 MaskBasis M;
 for(W w=p;w;w&=w-1)M.push(__builtin_ctzll(w));
 for(W w=q;w;w&=w-1)if(M.has(__builtin_ctzll(w)))return memo[{p,q}]=false;
 return memo[{p,q}]=true;
}
bool common(B a,B b,B c){
 auto [x,y]=pro[a];auto [u,v]=pro[b];auto [r,s]=pro[c];
 return commonpq(x|u|r,y|v|s);
}
long long early=0,base=0,packed=0,countS=0,need0=0;


B endpointpos(B x){
 B av=0;for(B y=x;y;y&=y-1){int j=fst(y);av|=Gi[j]|(pc(G[j])==1?G[j]:0);}
 return av;
}
B nodepos(B x){
 B av=0;for(B y=x;y;y&=y-1)av|=K[fst(y)];return av;
}
B internal(B x){
 B av=0;for(B y=x;y;y&=y-1){int j=fst(y);if(pc(G[j])==2)av|=1u<<j;}
 return av;
}
map<int,vector<Opt>> cacheopt;
int oldb=-1;
const vector<Opt>& opts(int b,int sh,bool pureW,const vector<B>&F){
 if(b!=oldb){cacheopt.clear();oldb=b;}
 int key=2*sh+pureW;
 auto it=cacheopt.find(key);if(it!=cacheopt.end())return it->second;
 vector<Opt> out;
 for(B x:F){
  auto q=pro[x];
  if(pureW&&q.bridge)continue;
  int k=pc(x);if(k>min(5,sh+1)||(k>sh&&!square(x,b)))continue;
  int e=need(x,b,sh);if(e>d)continue;
  out.push_back({x,nodepos(x),endpointpos(x),k,e,q.comp,q.bridge});
 }
 return cacheopt.emplace(key,move(out)).first->second;
}
// Test true physical assignments after purely geometric, K6 circulation and
// plane-cap filters; retained outputs still need real common positivity.
bool nb(B f){for(B y=f;y;y&=y-1){int j=fst(y);if(K[j]&~flood(f^(1u<<j),U[j]))return false;}return true;}
struct BOpt{Opt a;bool sq;};
map<int,vector<Opt>> pairs_cache;
map<int,vector<Opt>> big_cache;
int keyb=-1;
const vector<Opt>& rightopts(int b,int sh,bool big,const vector<B>&F){
 if(keyb!=b){keyb=b;pairs_cache.clear();big_cache.clear();}
 auto&C=big?big_cache:pairs_cache;
 if(auto it=C.find(sh);it!=C.end())return it->second;
 vector<Opt>O;
 for(B x:F){
  int k=pc(x);if(k!=(big?5:2))continue;
  if(big&&sh==4&&!square(x,b))continue;
  int e=need(x,b,sh);if(e>d)continue;
  auto q=pro[x];O.push_back({x,nodepos(x),endpointpos(x),k,e,q.comp,q.bridge});
 }
 if(!big)assert(!O.empty());
 return C.emplace(sh,move(O)).first->second;
}
map<int,vector<Opt>> opt_;
int oldOptb=-1;
const vector<Opt>&opts_(int b,int sh,int k,int pure,const vector<B>&F){
 if(oldOptb!=b){oldOptb=b;opt_.clear();}
 int key=(sh*7+k)*2+pure;
 if(auto q=opt_.find(key);q!=opt_.end())return q->second;
 vector<Opt>V;
 for(B a:F){
  int n=pc(a);if(n!=k)continue;
  if((k>sh&&!square(a,b))||(pure&&pro[a].bridge))continue;
  int e=need(a,b,sh);if(e>d)continue;
  auto q=pro[a];
  V.push_back({a,nodepos(a),endpointpos(a),k,e,q.comp,q.bridge});
 }
 return opt_.emplace(key,move(V)).first->second;
}
void runone(const Ch&h,const vector<B>&F,int b){
 int budget[16]={},joint[4][4]={},delta[4]={h.s[0]-(h.k[0]>=5?4:3),h.s[1]-h.k[1],h.s[2]-h.k[2],h.s[3]-(h.k[3]>=4?4:3)};
 for(int j=0;j<N;j++){
  int v=h.cap[j];
  for(int f=1;f<16;f++)budget[f]+=bool(v&f);
  for(int i=0;i<4;i++)for(int k=i+1;k<4;k++)if((v>>i&1)&&(v>>k&1))joint[i][k]++;
 }
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)joint[i][j]=max(0,joint[i][j]-delta[i]-delta[j]);
 B shared=((1u<<ne)-1)&~(1u<<b);
 const auto& Big=opts_(b,h.s[0],h.k[0],0,F);
 const auto& A=opts_(b,h.s[1],h.k[1],0,F);
 const auto& C=opts_(b,h.s[2],h.k[2],0,F);
 const auto& T=opts_(b,h.s[3],h.k[3],1,F);
 auto okpair=[&](Opt const&a,Opt const&x,int i,int j){
  return !(a.m&x.m)&&a.e+x.e<=d&&pc(a.av&x.av&shared)>=joint[i][j]&&need(a.m|x.m,b,budget[(1<<i)|(1<<j)])<=d;
 };
 for(const auto&a:A)for(const auto&c:C){
  if(!okpair(a,c,1,2)||!commonpq(a.comp|c.comp,a.bridge|c.bridge))continue;
  countS++;
  for(const auto&z:Big){
   if(a.e+c.e+z.e>d||!okpair(z,a,0,1)||!okpair(z,c,0,2))continue;
   if(need(a.m|c.m|z.m,b,budget[7])>d)continue;
   if(!commonpq(a.comp|c.comp|z.comp,a.bridge|c.bridge|z.bridge))continue;
   base++;
   for(const auto&t:T){
    if(a.e+c.e+z.e+t.e>d||!okpair(z,t,0,3)||!okpair(a,t,1,3)||!okpair(c,t,2,3))continue;
    B U=a.m|c.m|z.m|t.m;
    if(need(U,b,budget[15])>d||need(a.m|c.m|t.m,b,budget[14])>d||
       need(z.m|a.m|t.m,b,budget[11])>d||need(z.m|c.m|t.m,b,budget[13])>d)continue;
    packed++;
    array<Opt,4>O{z,a,c,t};array<B,10>J{};
    bool ok=true;
    for(int i=0;i<10;i++){
     B nz=0;for(int g=0;g<4;g++)if(!(h.a[i]>>g&1))nz|=O[g].m;
     J[i]=trim(~0u,nz);if(!J[i]){ok=false;break;}
    }
    if(!ok)continue;
    early++;
    if(testmain(h,b,O,internal(U),J)){
     ++live;cout<<idx<<" "<<w<<" "<<N<<" "<<d<<" "<<h.id<<" "<<b<<" "<<z.m<<" "<<a.m<<" "<<c.m<<" "<<t.m<<"\n";
    }
   }
  }
 }
}
int main(){
 for(int m=1;m<16;m++){vector<int>A;buildparts(m,0,A,parts[m]);}
 int n;cin>>n;vector<Ch>C(n);
 for(auto&a:C){
  cin>>a.N>>a.id;for(int&b:a.s)cin>>b;for(int&b:a.k)cin>>b;for(int&b:a.a)cin>>b;
  for(int i=0;i<a.N;i++)cin>>a.sup[i];for(int i=0;i<a.N;i++)cin>>a.cap[i];
  for(int m=0;m<16;m++){a.ok[m]=0;for(int j=0;j<a.N;j++)if((a.cap[j]&m)==m)a.ok[m]|=1u<<j;}
 }
 for(int i=0;i<30;i++){int a,b;cin>>a>>b;K[i]=1u<<a|1u<<b;U[i]=a;}
 cin>>n;vector<B>F(n);for(B&i:F){cin>>i;pro[i]=profile(i);}assert(n==8476);for(B&i:Ap)cin>>i;for(B&i:An)cin>>i;for(B&i:Cols)cin>>i;
 cin>>n;
 vector<vector<array<int,6>>> key(n);
 int m;cin>>m;
 for(int i=0;i<m;i++){
  int a;cin>>a;array<int,6>x;for(int &v:x)cin>>v;key[a].push_back(x);
 }
 for(idx=0;idx<n;idx++){
  int m;cin>>w>>N>>d>>n0>>ne>>m;vector<int>B0(m);for(int&i:B0)cin>>i;
  for(B&i:G)cin>>i;for(B&i:Gi)cin>>i;for(int i=0;i<n0;i++)cin>>Inv[i];
  for(auto v:key[idx]){
   int id=v[0],b=v[1];assert(C[id].N==N);array<Opt,4>W{};
   for(int k=0;k<4;k++)W[k].m=v[k+2];
   array<B,10>U0;U0.fill(~0u);
   B FF=0;for(auto a:W)FF|=a.m;
   if(testmain(C[id],b,W,internal(FF),U0)){
    ++live;cout<<idx<<" "<<w<<" "<<N<<" "<<d;for(int x:v)cout<<" "<<x;cout<<"\n";
   }
  }
 }
 cerr<<"exact support shared raw row boxes, chart/role keys "<<m<<" feasible role Hall assignments "
     <<matchings<<" coupled nodes "<<visit<<" live "<<live<<"\n";

 cerr<<"final physical spectra "<<countS<<" -- "<<base<<" -- "<<packed<<" -- "<<early<<" -- "<<live<<"\n";
}
