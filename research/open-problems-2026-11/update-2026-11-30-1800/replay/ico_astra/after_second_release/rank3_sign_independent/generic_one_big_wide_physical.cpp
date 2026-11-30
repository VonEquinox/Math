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
struct Ch{int N,id,s[4],a[10],cap[25];B sup[25],ok[16];};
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
 int p[25];fill(p,p+N,-1);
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
bool testmain(const Ch&h,int b,const array<Opt,4>&V,B Fin,const array<B,10>&U0){
 B needNZ[10],CC[30]={};
 for(int i=0;i<10;i++){
  needNZ[i]=0;for(int k=0;k<4;k++)if(!(h.a[i]>>k&1))needNZ[i]|=V[k].m;
 }
 auto sup_test=[&](const B r,bool exact){
  B rr[10];
  for(int s=0;s<10;s++)rr[s]=trim(r&U0[s],needNZ[s]);
  B e=0;
  for(int j=0;j<N;j++){
   bool ok=true;B u=0;
   for(B t=h.sup[j];t;t&=t-1){
    int i=fst(t);u|=rr[i];if(!rr[i]){ok=false;break;}
   }
   if(ok&&(!exact||!(r&~u)))e|=1u<<j;
  }
  return e;
 };
 for(int i=0;i<n0;i++)if(i!=b)if(!(CC[i]=sup_test(Inv[i],i<ne)))return false;
 vector<B> EX{0};
 append_subsets(EX,Fin,0,d);
 for(B ex:EX){
  vector<B>M;bool ok=true;int req[30]={};
  for(int i=0;i<4&&ok;i++){
   for(B t=V[i].m;t;t&=t-1){
    int j=fst(t);
    if(ex>>j&1){
     B q=sup_test(Cols[j],false)&h.ok[1<<i];if(!q){ok=false;break;}M.push_back(q);
    }else for(B m=G[j];m;m&=m-1)req[fst(m)]|=1<<i;
   }
  }
  if(!ok)continue;
  int spare=d-pc(ex);
  vector<vector<vector<B>>> W0;
  for(int j=0;j<n0;j++)if(j!=b){
   if(j>=ne||pc(req[j])<=1||!spare){
    B u=CC[j]&h.ok[req[j]];if(!u){ok=false;break;}M.push_back(u);
   }else{
    vector<vector<B>> R0;
    for(const auto&part:parts[req[j]]){
     if(part.size()>unsigned(spare+1))continue;
     vector<B>R1;
     for(int a:part)if(B u=CC[j]&h.ok[a])R1.push_back(u);else break;
     if(R1.size()==part.size())R0.push_back(R1);
    }
    if(R0.empty()){ok=false;break;}
    sort(R0.begin(),R0.end(),[](auto&a,auto&b){return a.size()<b.size();});
    W0.push_back(R0);
   }
  }
  if(ok){
   sort(W0.begin(),W0.end(),[](auto&a,auto&b){return a.size()<b.size();});
   if(search(W0,0,spare,M))return true;
  }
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
void runone(const Ch&h,const vector<B>&F,int b){
 int budget[16]={},jcap[4][4]={},delta[4]={h.s[0]-4,h.s[1]-2,h.s[2]-2,h.s[3]-2};
 for(int j=0;j<N;j++){
  int z=h.cap[j];
  for(int f=1;f<16;f++)budget[f]+=bool(z&f);
  for(int i=0;i<4;i++)for(int a=i+1;a<4;a++)if((z>>i&1)&&(z>>a&1))jcap[i][a]++;
 }
 int shared[4][4]={};
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)shared[i][j]=max(0,jcap[i][j]-delta[i]-delta[j]);
 B select=((1u<<ne)-1)&~(1u<<b);
 const auto&O0=rightopts(b,h.s[0],true,F);
 array<vector<Opt> const*,3>Os{};
 for(int i=0;i<3;i++)Os[i]=&rightopts(b,h.s[i+1],false,F);
 auto join=[&](const Opt&a,const Opt&x,int i,int j)->bool{
  return !(a.m&x.m)&&a.e+x.e<=d&&pc(a.av&x.av&select)>=shared[i][j]
         &&commonpq(a.comp|x.comp,a.bridge|x.bridge)
         &&need(a.m|x.m,b,budget[(1<<i)|(1<<j)])<=d;
 };
 for(const auto&a:O0){
  countS++;
  array<vector<Opt>,3>L0;
  for(int k=0;k<3;k++)for(const auto&x:*Os[k])if(join(a,x,0,k+1))L0[k].push_back(x);
  for(const auto&x:L0[0])for(const auto&y:L0[1]){
   if(a.e+x.e+y.e>d||!join(x,y,1,2))continue;
   if(need(a.m|x.m|y.m,b,budget[7])>d)continue;
   W cv=a.comp|x.comp|y.comp,br=a.bridge|x.bridge|y.bridge;
   if(!commonpq(cv,br))continue;
   base++;
   for(const auto&z:L0[2]){
    if(a.e+x.e+y.e+z.e>d||!join(x,z,1,3)||!join(y,z,2,3))continue;
    W c=cv|z.comp,v=br|z.bridge;
    if(!commonpq(c,v))continue;
    B T=a.m|x.m|y.m|z.m;
    if(need(T,b,budget[15])>d||need(a.m|x.m|z.m,b,budget[11])>d||
       need(a.m|y.m|z.m,b,budget[13])>d||need(x.m|y.m|z.m,b,budget[14])>d)continue;
    packed++;
    array<Opt,4>W0{a,x,y,z};array<B,10>X0;
    bool ok=true;
    for(int i=0;i<10;i++){
     B nz=0;for(int q=0;q<4;q++)if(!(h.a[i]>>q&1))nz|=W0[q].m;
     X0[i]=trim(~0u,nz);
     if(!X0[i]){ok=false;break;}
    }
    if(!ok)continue;
    early++;
    if(testmain(h,b,W0,internal(T),X0)){
     live++;
     cout<<idx<<" "<<w<<" "<<N<<" "<<d<<" "<<h.id<<" "<<b<<" "<<a.m<<" "<<x.m<<" "<<y.m<<" "<<z.m<<"\n";
    }
   }
  }
 }
}
int main(){
 for(int m=1;m<16;m++){vector<int>A;buildparts(m,0,A,parts[m]);}
 int n;cin>>n;vector<Ch>C(n);
 for(auto&a:C){
  cin>>a.N>>a.id;for(int&b:a.s)cin>>b;for(int&b:a.a)cin>>b;
  for(int i=0;i<a.N;i++)cin>>a.sup[i];for(int i=0;i<a.N;i++)cin>>a.cap[i];
  for(int m=0;m<16;m++){a.ok[m]=0;for(int j=0;j<a.N;j++)if((a.cap[j]&m)==m)a.ok[m]|=1u<<j;}
 }
 for(int i=0;i<30;i++){int a,b;cin>>a>>b;K[i]=1u<<a|1u<<b;U[i]=a;}
 cin>>n;vector<B>F(n);for(B&i:F){cin>>i;pro[i]=profile(i);}assert(n==8446);for(B&i:Ap)cin>>i;for(B&i:An)cin>>i;for(B&i:Cols)cin>>i;
 cin>>n;
 for(idx=0;idx<n;idx++){
  int m;cin>>w>>N>>d>>n0>>ne>>m;vector<int>B0(m);for(int&i:B0)cin>>i;for(B&i:G)cin>>i;for(B&i:Gi)cin>>i;for(int i=0;i<n0;i++)cin>>Inv[i];
  oldb=-1;cacheopt.clear();keyb=-1;pairs_cache.clear();big_cache.clear();
  for(auto&a:C)if(a.N==N){
   for(int b:B0)runone(a,F,b);
   cerr<<"inventory "<<idx<<" N="<<N<<" chart "<<a.id<<" small "<<countS<<" coflow triples "<<base<<" full-cap "<<packed<<" row prematch "<<early<<" live "<<live<<"\n";
  }
 }
 cerr<<"final physical spectra "<<countS<<" -- "<<base<<" -- "<<packed<<" -- "<<early<<" -- "<<live<<"\n";
}
