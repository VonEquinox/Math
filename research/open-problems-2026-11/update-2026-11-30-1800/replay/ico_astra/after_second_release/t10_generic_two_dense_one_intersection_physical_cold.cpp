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
struct Ch{int N,id,t,s[4],a[10],cap[28];B sup[28],ok[16];};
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
bool repair(B original,B pool,B released,int b,int cap,int cost,int left){
 if(!left){
  B u=0;for(B e=original^released;e;e&=e-1)u|=G[fst(e)];
  return pc(u&~(1u<<b))+cost<=cap;
 }
 if(pc(pool)<left)return false;
 for(;pool;pool&=pool-1){
  B e=pool&-pool;
  if(repair(original,pool^e,released|e,b,cap,cost,left-1))return true;
 }
 return false;
}
int need(B f,int b,int s){
 B u=0,p=0;for(B e=f;e;e&=e-1){int j=fst(e);u|=G[j];if(pc(G[j])==2)p|=1u<<j;}
 int cost=pc(u&~(1u<<b))-s;
 if(cost<=0)return 0;
 for(int k=cost;k<=d;k++)if(repair(f,p,0,b,s,k,k))return k;
 return d+1;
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
// Independent dual-side BFS alternating augmentations.
bool match(const vector<B>&C){
 if(C.size()>unsigned(N))return false;
 int nr=C.size(),got=0;B CM[28]={};
 for(int i=0;i<nr;i++)for(B t=C[i];t;t&=t-1)CM[fst(t)]|=1u<<i;
 int left[28],right[28];fill(left,left+nr,-1);fill(right,right+N,-1);
 for(int root=N-1;root>=0;root--){
  if(right[root]>=0)continue;int fr[28],q0=0,q1=1,from[28];fr[0]=root;
  fill(from,from+nr,-1);B seenl=0,seenr=1u<<root;int endpoint=-1;
  while(q0<q1&&endpoint<0){
   int i=fr[q0++];for(B t=CM[i]&~seenl;t;t&=t-1){
    int a=fst(t);seenl|=1u<<a;from[a]=i;
    if(left[a]<0){endpoint=a;break;}
    int newr=left[a];if(!(seenr>>newr&1)){seenr|=1u<<newr;fr[q1++]=newr;}
   }
  }
  if(endpoint<0)continue;
  for(int a=endpoint;a>=0;){
   int r=from[a],old=right[r];right[r]=a;left[a]=r;a=old;
  }
  if(++got==nr)return true;
 }
 return nr==0;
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
bool testmain(const Ch&h,int b,B c,array<Opt,3> fo,B Fadv,const array<B,10>&U0){
 B FA[4]={fo[0].m,fo[1].m,fo[2].m,c},AA[10];
 for(int i=0;i<10;i++){
  AA[i]=0;for(int k=0;k<4;k++)if(!(h.a[i]>>k&1))AA[i]|=FA[k];
 }
 B inv[30]={},reqs[16]={};
 for(int j=0;j<30;j++)for(B t=Gi[j]|(pc(G[j])==1?G[j]:0);t;t&=t-1)inv[fst(t)]|=1u<<j;
 int must=(h.s[2]==1?4:0)|((h.s[3]==1||(h.t==2&&h.s[3]==2))?8:0);
 for(int i=0;i<2;i++)if(h.s[i]==3||pc(FA[i])>h.s[i])must|=1<<i;
 for(int j=0;j<N;j++)for(int k=0;k<16;k++)if(((h.cap[j]&must)&k)==(h.cap[j]&must))reqs[k]|=1u<<j;
 int positions[30]={};for(int j=0;j<n0;j++)for(int i=0;i<4;i++)if(inv[j]&FA[i])positions[j]|=1<<i;
 B CC[30]={};
 auto sup_test=[&](const B r,bool exact){
  B rr[10];
  for(int s=0;s<10;s++)rr[s]=trim(r&U0[s],AA[s]);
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
 for(int i=0;i<n0;i++)if(i!=b){CC[i]=sup_test(Inv[i],i<ne)&reqs[positions[i]];
    if(Jdense&&!(Jdense>>i&1))for(int j=0;j<N;j++)if(h.cap[j]&7)CC[i]&=~(1u<<j);if(!CC[i])return false;}
 vector<B> EX{0};
 append_subsets(EX,Fadv,0,d);
 for(B ex:EX){
  {
   vector<B>M;bool ok=true;int req[30]={};
   for(int i=0;i<4;i++){
    for(B t=FA[i];t;t&=t-1){
     int j=fst(t);
     if(ex>>j&1){
      B q=sup_test(Cols[j],false)&h.ok[1<<i]&reqs[1<<i];if(!q){ok=false;break;}M.push_back(q);
     }else for(B m=G[j];m;m&=m-1)req[fst(m)]|=1<<i;
    }
    if(!ok)break;
   }
   if(ok){
    int spare=d-pc(ex);
    vector<vector<vector<B>>> W;
    for(int j=0;j<n0;j++)if(j!=b){
     if(j>=ne||pc(req[j])<=1||!spare){
      B u=CC[j]&h.ok[req[j]];if(!u){ok=false;break;}M.push_back(u);
     }else{
      vector<vector<B>> A;
      for(const auto&p:parts[req[j]]){
       if(p.size()>unsigned(spare+1))continue;
       vector<B>V;
       for(int a:p)if(B u=CC[j]&h.ok[a])V.push_back(u);else break;
       if(V.size()==p.size())A.push_back(V);
      }
      if(A.empty()){ok=false;break;}
      sort(A.begin(),A.end(),[](auto&a,auto&b){return a.size()<b.size();});
      W.push_back(A);
     }
    }
    if(ok){
     sort(W.begin(),W.end(),[](auto&a,auto&b){return a.size()<b.size();});
     if(search(W,0,spare,M))return true;
    }
   }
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
int rank2(const vector<B>&Z,int skip){
 B p[6]={};int r=0;
 for(int i=0;i<(int)Z.size();i++)if(i!=skip){
  B x=Z[i];while(x){
   int j=fst(x);
   if(p[j])x^=p[j];else{p[j]=x;r++;break;}
  }
 }
 return r;
}
static bool hcan(B f,B h){
 vector<B>Z{h};for(;f;f&=f-1)Z.push_back(K[fst(f)]);
 int r=rank2(Z,-1);
 for(int i=0;i<(int)Z.size();i++)if(rank2(Z,i)!=r)return false;
 return true;
}
void runone(const Ch&h,const vector<B>&F,int b){
 int budget[16]={},overlap[4][4]={},lower[4]={3,3,1,h.t};bool shared[4]={};
 for(int i=2;i<4;i++)shared[i]=true;
 for(int j=0;j<N;j++){
  int c=h.cap[j];
  for(int k=1;k<16;k++)budget[k]+=bool(c&k);
  for(int i=0;i<4;i++)if(c>>i&1)for(int k=i+1;k<4;k++)overlap[i][k]+=bool(c>>k&1);
  for(int i=2;i<4;i++)if(c>>i&1)shared[i]&=bool((h.s[0]==3&&(c&1))||(h.s[1]==3&&(c&2)));
 }
 auto shNeed=[&](int i,int j){return max(0,overlap[i][j]+lower[i]+lower[j]-h.s[i]-h.s[j]);};
 const auto&Oa=opts(b,h.s[0],false,F);
 const auto&Ob=opts(b,h.s[1],false,F);
 B selected=(1u<<ne)-1,bz=1u<<b;
 for(int j=0;j<30;j++){
  B p=1u<<j;
  if(shared[2]&&(pc(G[j])!=2||pc(G[j]&~bz)>h.s[2]))continue;
  int u=need(p,b,h.s[2]);if(u>d)continue;
  B ends=K[j];
  vector<B> Q;
  if(h.t==1){for(int k=0;k<30;k++)if(k!=j&&K[k]==ends)Q.push_back(1u<<k);}
  else for(int k=0;k<30;k++)for(int l=k+1;l<30;l++)
    if(k!=j&&l!=j&&(K[k]^K[l])==ends)Q.push_back((1u<<k)|(1u<<l));
  for(B q:Q){
   B sm=p|q;
   B req=0;for(B v=q;v;v&=v-1)req|=G[fst(v)];
   if(shared[3]&&(internal(q)!=q||pc(req&~bz)>h.s[3]))continue;
   int v=need(q,b,h.s[3]);if(u+v>d||need(sm,b,budget[12])>d)continue;
   ++countS;
   array<vector<Opt>,2> DD;
   B ppos=endpointpos(p),qpos=endpointpos(q);
   for(int i=0;i<2;i++)for(const auto&x:(i?Ob:Oa)){
    if(x.m&sm||u+v+x.e>d||x.k+min(5,h.s[1-i]+1)<10-h.t)continue;
    if(pc(x.av&ppos&selected)<shNeed(i,2)||pc(x.av&qpos&selected)<shNeed(i,3))continue;
    if(!hcan(x.m,ends))continue;
    if(need(x.m|sm,b,budget[12|(1<<i)])>d)continue;
    DD[i].push_back(x);
   }
   for(const auto&a:DD[0])for(const auto&z:DD[1]){
    if(a.m&z.m||a.e+z.e+u+v>d||a.k+z.k<10-h.t||(a.nodes|z.nodes|nodepos(sm))!=63)continue;
    if(pc(a.av&z.av&selected)<shNeed(0,1))continue;
    if(need(a.m|z.m,b,budget[3])+u+v>d)continue;
    ++base;
    if(need(a.m|z.m|sm,b,budget[15])>d)continue;
    ++packed;
    B FA[4]={a.m,z.m,p,q},AA[10];array<B,10>X;
    bool ok=true;
    for(int i=0;i<10;i++){
     AA[i]=0;for(int k=0;k<4;k++)if(!(h.a[i]>>k&1))AA[i]|=FA[k];
     X[i]=trim(~0u,AA[i]);if(!X[i]){ok=false;break;}
    }
    if(!ok)continue;
    ++early;
    B adv=internal(a.m|z.m|(shared[2]?0:p)|(shared[3]?0:q));
    if(testmain(h,b,q,{a,z,{p,0,0,1,u}},adv,X)){
     ++live;
     cout<<idx<<" "<<w<<" "<<N<<" "<<d<<" "<<h.id<<" "<<b<<" "<<q<<" "<<a.m<<" "<<z.m<<" "<<p<<"\n";
    }
   }
  }
 }
}
int main(){
 for(int m=1;m<16;m++){vector<int>A;buildparts(m,0,A,parts[m]);}
 int n;cin>>n;vector<Ch>C(n);
 for(auto&a:C){
  cin>>a.N>>a.id>>a.t;for(int&b:a.s)cin>>b;for(int&b:a.a)cin>>b;
  for(int i=0;i<a.N;i++)cin>>a.sup[i];for(int i=0;i<a.N;i++)cin>>a.cap[i];
  for(int m=0;m<16;m++){a.ok[m]=0;for(int j=0;j<a.N;j++)if((a.cap[j]&m)==m)a.ok[m]|=1u<<j;}
 }
 for(int i=0;i<30;i++){int a,b;cin>>a>>b;K[i]=1u<<a|1u<<b;U[i]=a;}
 cin>>n;vector<B>F(n);for(B&i:F){cin>>i;pro[i]=profile(i);}assert(n==8011);for(B&i:Ap)cin>>i;for(B&i:An)cin>>i;for(B&i:Cols)cin>>i;
 cin>>n;
 for(idx=0;idx<n;idx++){
  int m;cin>>w>>N>>d>>n0>>ne>>m;vector<int>B0(m);for(int&i:B0)cin>>i;for(B&i:G)cin>>i;for(B&i:Gi)cin>>i;for(int i=0;i<n0;i++)cin>>Inv[i];
  oldb=-1;cacheopt.clear();
  reverse(C.begin(),C.end());reverse(F.begin(),F.end());reverse(B0.begin(),B0.end());
  for(auto&a:C)if(a.N==N){
   for(int b:B0)runone(a,F,b);
   cerr<<"inventory "<<idx<<" N="<<N<<" chart "<<a.id<<" small "<<countS<<" coflow triples "<<base<<" full-cap "<<packed<<" row prematch "<<early<<" live "<<live<<"\n";
  }
 }
 cerr<<"final physical spectra "<<countS<<" -- "<<base<<" -- "<<packed<<" -- "<<early<<" -- "<<live<<"\n";
}
