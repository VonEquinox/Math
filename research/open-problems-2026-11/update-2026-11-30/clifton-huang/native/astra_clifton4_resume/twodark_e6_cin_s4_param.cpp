#include "two_phase_low_cover.h"
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <iostream>
#include <vector>
#include <tuple>
#include <utility>
using namespace std;using B=twinlow::B;using LL=long long;const int P=15,Q=63,J=48;int C=0x82c,M=1;
int pc(int x){return __builtin_popcount((unsigned)x);}int tabs[4096];
struct Form{B hit;int ty,pos,neg;};vector<Form> V[4096];B Pa[4096],DUO,ONE,LIGHT;vector<int> X;twinlow::Solver LOW;
struct Cov{B a,b,c,d;
 void add(const B&x){d|=c&x;c|=b&x;b|=a&x;a|=x;}
 bool okay()const{return (DUO&~b).none()&&(ONE&~a).none();}
};struct Basis{array<int,12>a{};int k=0;
 bool add(int x){for(int j=11;j>=0;j--)if(x>>j&1){if(a[j])x^=a[j];else{a[j]=x;k++;return true;}}return false;}
};
vector<int>R,inner;int b[12],A[7],ED,NB,capG;bool inE[4096];int nR,sz;LL pNodes,realLeaves,trueSets,partitionCalls,forbSet,araw;array<int,7>witness{};
vector<int> row_opts[7];Cov av[8];int choice[7];int possRows[7];
unordered_map<LL,bool> partCache;
bool p_search(vector<int>&V,int p){
 int m=V.size();if(p<=1)return true;if(m<2*p)return false;int n=1<<m;vector<int>Z(n);
 for(int b=1;b<n;b++){Z[b]=Z[b&(b-1)]^V[__builtin_ctz(b)];}
 vector<vector<int>>M(m);for(int b=1;b<n;b++)if(!Z[b]&&(pc(b)<=m-2*(p-1)))M[__builtin_ctz(b)].push_back(b);
 vector<int>seen(n,100);auto go=[&](auto&&go,int c,int k)->bool{
  if(k<=1)return true;if(pc(c)<2*k)return false;if(seen[c]<=k)return false;
  // M was prepared with the first-step maximal size only, so it includes all subsequent options through their own smaller available complement when pc(c) drops.
  int i=__builtin_ctz(c);for(auto t:M[i])if((t&c)==t&&pc(c^t)>=2*(k-1)&&go(go,c^t,k-1))return true;
  seen[c]=min(seen[c],k);return false;
 };
 return go(go,n-1,p);
}
bool impl_partition(){
 int c[12]={};for(int j=0;j<7;j++)for(int t=0;t<12;t++)if(A[j]>>t&1)c[t]|=1<<j;
 for(int s=0;s<128;s++){
  int j=pc(s);if(j<3||j>5)continue;vector<int>L;for(int x:c)if(x&s)L.push_back(x&s);int m=L.size();if(m>2*j)continue;
  if(m<=j+1)return true;
  sort(L.begin(),L.end()); // count by each distinct row-signature with multiplicities. Use exact canonical textual key instead of a hash as proof key.
  partitionCalls++;
  if(p_search(L,m-j))return true;
 }
 return false;
}
bool fit(int j,int rare,Cov x){
 if(j==7){
  if(!x.okay())return false;
  B T=(DUO&~x.c)|(LIGHT&~x.b),U=(DUO&x.c&~x.d)|(LIGHT&x.b&~x.c);
  if(!LOW.possible(T,U))return false;
  for(int i=0;i<7;i++)witness[i]=choice[i];return true;
 }
 // Per point add the forward union capacities of all still-unused row positions.
 auto y=x;y.d|=x.c&av[j].a;y.d|=x.b&av[j].b;y.c|=(x.b&av[j].a)|(x.a&av[j].b)|av[j].c;y.b|=(x.a&av[j].a)|av[j].b;y.a|=av[j].a;if(!y.okay())return false;
 int r=possRows[j];for(int o:row_opts[r]){auto &f=V[A[r]][o];if(f.ty&&rare)continue;choice[r]=o;auto z=x;z.add(f.hit);if(fit(j+1,rare||f.ty,z))return true;}
 return false;
}
struct SevenKey{array<int,7>a;bool operator==(const SevenKey&b)const{return a==b.a;}};struct Hash{size_t operator()(const SevenKey&a)const{size_t f=0;for(int x:a.a)f=f*8191+x;return f;}};unordered_set<SevenKey,Hash> Seen;
bool testG(){
 SevenKey z;for(int i=0;i<7;i++)z.a[i]=A[i];sort(z.a.begin(),z.a.end());if(!Seen.insert(z).second)return false;araw++;
 Cov Qc{};for(int i=0;i<7;i++)Qc.add(Pa[A[i]]);if(!Qc.okay())return false;
 B tight=(DUO&Qc.b&~Qc.c)|(ONE&Qc.a&~Qc.b);array<B,7>union_{};
 for(int j=0;j<7;j++){
  auto&v=row_opts[j];v.clear();int u=A[j];B need=tight&Pa[u];
  for(int k=0;k<(int)V[u].size();k++)if((need&~V[u][k].hit).none()){v.push_back(k);union_[j]|=V[u][k].hit;}
  if(v.empty())return false;
  possRows[j]=j;
 }
 trueSets++;Cov can{};for(auto &u:union_)can.add(u);if(!can.okay())return false;
 sort(possRows,possRows+7,[](int a,int b){return row_opts[a].size()<row_opts[b].size();});
 av[7]={};for(int j=6;j>=0;j--){av[j]=av[j+1];av[j].add(union_[possRows[j]]);}
 realLeaves++;if(impl_partition()){forbSet++;return false;}return fit(0,0,{});
}
bool fill(int at,int seenE,int rare,int start,Basis B0){
 pNodes++;
 if(at==7){assert(B0.k==7);return testG();}
 for(int j=start;j<=int(R.size())-(7-at);j++){int r=R[j],rf=(pc(r)==6);if((seenE+inE[r]>capG)||(rare+rf>1))continue;Basis c=B0;if(!c.add(r))continue;
  A[at]=r;if(fill(at+1,seenE+inE[r],rare+rf,j+1,c))return true;}
 return false;
}
struct Gr{vector<int>a;int ra;};map<int,vector<Gr>> g;
void grp(int at,int k,int want,int r,int rare,vector<int>&cur){
 if((int)cur.size()==want-1){
  int x=r^k;if(x<=at||(pc(x)!=4&&pc(x)!=6)||!inE[x]||rare+(pc(x)==6)>1)return;
  cur.push_back(x);g[k].push_back({cur,rare+(pc(x)==6)});cur.pop_back();return;
 }
 for(int x:inner){if(x<=at||rare+(pc(x)==6)>1)continue;
  cur.push_back(x);grp(x,k,want,r^x,rare+(pc(x)==6),cur);cur.pop_back();
 }
}
bool preGrp(const Gr&a,const Gr&b){
 int at=0,rare=a.ra+b.ra;if(rare>1||a.a.size()+b.a.size()>capG)return false;Basis bb;bb.add(P);bb.add(Q);
 for(auto*p:{&a,&b})for(int j=0;j<(int)p->a.size();j++){int z=p->a[j];for(int k=0;k<at;k++)if(A[k]==z)return false;A[at++]=z;
  if(j+1<(int)p->a.size()&&!bb.add(z))return false;}
 assert(bb.k==at);return fill(at,at,rare,0,bb);
}
void allopts(){
 for(int x=1;x<2048;x++){
  bool p=pc(x&P)&1,q=pc(x&Q)&1,c=pc(x&C)&1;if(!(p||(M==1&&q&&c)))continue;
  int i=X.size();if(p&&q)DUO.set(i);else {ONE.set(i);if(p)LIGHT.set(i);}X.push_back(x);
 }assert(X.size()==(M==1?1280:1024));LOW.init(P,Q,C,M,X);
 for(int r=1;r<4096;r++)if(pc(r)==4||pc(r)==6){
  for(int i=0;i<(int)X.size();i++)if(pc(r&X[i])&1)Pa[r].set(i);
  auto add=[&](int ty,int p,int q,int v){Form f{};f.ty=ty;f.pos=p;f.neg=q;for(int i=0;i<(int)X.size();i++)if(pc(X[i]&p)-v*pc(X[i]&q)==1)f.hit.set(i);V[r].push_back(f);};
  if(pc(r)==4){for(int n=1;n<4096;n*=2)if(r&n)add(0,r^n,n,1);else add(1,r,n,2);}
  else for(int n=r;n;n=(n-1)&r)if(pc(n)==2)add(1,r^n,n,1);
 }
}
bool has(Basis a,int r){return !a.add(r);}
int main(int ac,char**av){
 assert(ac==6);int lo=atoi(av[2]),hi=atoi(av[3]);C=strtol(av[4],nullptr,16);M=atoi(av[5]);assert(pc(C)==4&&pc(C&P)>=1&&pc(C&P)<=2&&(M==1||M==4));allopts();ifstream f(av[1]);
 int id,mu,k,total=0,alive=0,passes=0;int checked=0;
 for(int ord=0;f>>id>>mu>>ED>>k;ord++){
  assert(ED==6);NB=6;capG=3;for(int i=0;i<NB;i++)f>>b[i];R.resize(k);for(int&r:R)f>>r;if(ord<lo||ord>=hi)continue;checked++;total+=mu;
  int aP=-1,aJ=-1;for(int j=0;j<NB;j++)if((b[j]&P)==P)aP=j;
  if(aP<0||pc(b[aP]&C)!=2){printf("%d %d %d 0 type\n",ord,id,mu);continue;}
  for(int j=0;j<NB;j++)if(j!=aP&&(b[j]&C)){assert(aJ<0);aJ=j;}
  assert(aJ>=0&&pc(b[aJ]&C)==2);
  int jr=b[aJ]&J;assert(jr==0||jr==J);
  int mp0=b[aJ]&C,mp1=mp0^jr;
  assert(mp0!=jr&&mp0);
  vector<int> out4,out6,in4;int out_sample=0;
  for(int r:R){if(all_of(b,b+NB,[&](int d){return !(pc(d&r)&1);})){
    if(pc(r)==4)in4.push_back(r);
   }else{out_sample=r;
    if(pc(r)==4)out4.push_back(r);
    else if((r&b[aJ])==mp0||(pc(mp1)==2&&(r&b[aJ])==mp1))out6.push_back(r);
   }}
  assert(out_sample);
  if(!(pc(out_sample&b[aP])&1)||(pc(out_sample&b[aJ])&1)){printf("%d %d %d 0 syndrome\n",ord,id,mu);continue;}
  sort(in4.begin(),in4.end());vector<pair<int,int>> ps;
  for(int a:in4)if(a!=P)for(int v:{P,Q}){int c=a^v;if(c>a&&c!=P&&binary_search(in4.begin(),in4.end(),c))ps.emplace_back(a,c);}
  vector<pair<array<int,4>,Basis>> caps;
  for(int i=0;i<(int)out4.size();i++)for(int j=i+1;j<(int)out4.size();j++)for(int k=j+1;k<(int)out4.size();k++)for(int u:out6){
   Basis h;h.add(P);h.add(Q);
   int a=out4[i],b=out4[j],c=out4[k];if(!h.add(a)||!h.add(b)||!h.add(c)||!h.add(u))continue;
   assert(h.k==6);
   if(!has(h,C)||!has(h,3)||!has(h,5)||!has(h,9))continue;
   caps.push_back({{a,b,c,u},h});
  }
  passes+=mu;pNodes=realLeaves=trueSets=partitionCalls=forbSet=araw=0;Seen.clear();bool yes=false;
  for(auto [a,b]:ps){
   if(yes)break;
   A[0]=P;A[1]=a;A[2]=b;
   for(auto &[U,h]:caps){if(has(h,a))continue;for(int i=0;i<4;i++)A[3+i]=U[i];pNodes++;if(testG()){yes=true;break;}}
  }
  alive+=yes*mu;
  printf("%d %d %d %d %zu %zu %zu %zu %lld %lld %lld %lld %lld %lld",ord,id,mu,int(yes),out4.size(),out6.size(),ps.size(),caps.size(),pNodes,araw,trueSets,realLeaves,forbSet,partitionCalls);
  if(yes)for(int j=0;j<7;j++){auto&x=V[A[j]][witness[j]];printf(" %03x:%03x:%03x",A[j],x.pos,x.neg);}puts("");fflush(stdout);
 }
 printf("TOTAL L=%d passes=%d live=%d reps=%d\n",total,passes,alive,checked);
}
