#include "low_dark_pair_syndromes.h"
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
using namespace std;using B=bitset<768>;using LL=long long;const int P=15,Q=63,J=48,C=C_MASK;
int pc(int x){return __builtin_popcount((unsigned)x);}int tabs[4096];
struct Form{B hit;int ty,pos,neg;};vector<Form> V[4096];B Pa[4096],DUO,TRI;vector<int> X;
struct Cov{B a,b,c,d;
 void add(const B&x){d|=c&x;c|=b&x;b|=a&x;a|=x;}
 bool okay()const{return (DUO&~b).none()&&(TRI&~c).none();}
};struct Basis{array<int,12>a{};int k=0;
 bool add(int x){for(int j=11;j>=0;j--)if(x>>j&1){if(a[j])x^=a[j];else{a[j]=x;k++;return true;}}return false;}
};
vector<int>R,inner;int b[12],A[7],ED,NB,capG;bool inE[4096];int nR,sz;LL pNodes,realLeaves,trueSets,partitionCalls,forbSet,araw;array<int,7>witness{};
vector<int> row_opts[7];Cov av[8];int choice[7];int possRows[7],din[768],dcl[768];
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
  int j=pc(s);if(j<3||j>6)continue;vector<int>L;for(int x:c)if(x&s)L.push_back(x&s);int m=L.size();if(m>2*j)continue;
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
  ldark::B D[2],E[2];B y2=DUO&~x.c,y3=DUO&x.c&~x.d;
  for(int i=y2._Find_first();i<768;i=y2._Find_next(i))D[dcl[i]].set(din[i]);
  for(int i=y3._Find_first();i<768;i=y3._Find_next(i))E[dcl[i]].set(din[i]);
  if(!ldark::low_pairs(D[0],E[0],D[1],E[1]))return false;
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
 B tight=(DUO&Qc.b&~Qc.c)|(TRI&Qc.c&~Qc.d);array<B,7>union_{};
 for(int j=0;j<7;j++){
  auto&v=row_opts[j];v.clear();int u=A[j];B need=tight&Pa[u];
  for(int k=0;k<(int)V[u].size();k++)if((need&~V[u][k].hit).none()){v.push_back(k);union_[j]|=V[u][k].hit;}
  if(v.empty())return false;
  possRows[j]=j;
 }
 trueSets++;Cov can{};for(auto &u:union_)can.add(u);if(!can.okay())return false;
 sort(possRows,possRows+7,[](int a,int b){return row_opts[a].size()<row_opts[b].size();});
 av[7]={};for(int j=6;j>=0;j--){av[j]=av[j+1];av[j].add(union_[possRows[j]]);}
 realLeaves++;if(!fit(0,0,{}))return false;if(impl_partition()){forbSet++;return false;}return true;
}
bool fill(int at,int seenE,int rare,int start,Basis B0){
 pNodes++;
 if(at==7){assert(B0.k==7);return testG();}
 for(int j=start;j<=int(R.size())-(7-at);j++){int r=R[j],rf=(pc(r)==6);if((seenE+inE[r]>capG)||(rare+rf>1))continue;Basis c=B0;if(!c.add(r))continue;
  A[at]=r;if(fill(at+1,seenE+inE[r],rare+rf,j+1,c))return true;}
 return false;
}
struct Gr{vector<int>a;int ra;};map<int,vector<Gr>> g;
const int Pat[5][3]={{P,P,P},{P,P,J},{P,P,C},{P,P,C^Q},{P,C,C^Q}};
bool preGrp(const Gr&a,const Gr&b,const Gr&c){
 int at=0,rare=a.ra+b.ra+c.ra;if(rare>1||a.a.size()+b.a.size()+c.a.size()>capG)return false;Basis bb;bb.add(P);bb.add(Q);bb.add(C);
 for(auto*p:{&a,&b,&c})for(int j=0;j<(int)p->a.size();j++){int z=p->a[j];for(int k=0;k<at;k++)if(A[k]==z)return false;A[at++]=z;
  if(j+1<(int)p->a.size()&&!bb.add(z))return false;}
 assert(bb.k==at);return fill(at,at,rare,0,bb);
}
void allopts(){
 for(int x=1;x<2048;x++){
  bool p=pc(x&P)&1,q=pc(x&Q)&1,c=pc(x&C)&1;if(!(p&&(q||c)))continue;
  int i=X.size();if(q)DUO.set(i);else TRI.set(i);X.push_back(x);
 }assert(X.size()==768);
 for(int r=1;r<4096;r++)if(pc(r)==4||pc(r)==6){
  for(int i=0;i<768;i++)if(pc(r&X[i])&1)Pa[r].set(i);
  auto add=[&](int ty,int p,int q,int v){Form f{};f.ty=ty;f.pos=p;f.neg=q;for(int i=0;i<768;i++)if(pc(X[i]&p)-v*pc(X[i]&q)==1)f.hit.set(i);V[r].push_back(f);};
  if(pc(r)==4){for(int n=1;n<4096;n*=2)if(r&n)add(0,r^n,n,1);else add(1,r,n,2);}
  else for(int n=r;n;n=(n-1)&r)if(pc(n)==2)add(1,r^n,n,1);
 }
}
int main(int ac,char**av){assert(ac==2||ac==4);int lo=ac==4?atoi(av[2]):0,hi=ac==4?atoi(av[3]):1000000;allopts();ldark::init();int tt[2]={};
 for(int i=0;i<768;i++)if(DUO[i]){int j=pc(X[i]&C)&1;assert(ldark::X[j][tt[j]]==X[i]);dcl[i]=j;din[i]=tt[j]++;}
 assert(tt[0]==256&&tt[1]==256);ifstream f(av[1]);int id,mu,k,total=0,alive=0;
 for(int ord=0;f>>id>>mu>>ED>>k;ord++){
  NB=12-ED;capG=ED==6?5:ED-1;for(int i=0;i<NB;i++)f>>b[i];R.resize(k);for(int&r:R)f>>r;if(ord<lo||ord>=hi)continue;
  total+=mu;inner.clear();g.clear();
  for(int r:R){bool t=all_of(b,b+NB,[&](int b){return !(pc(r&b)&1);});inE[r]=t;if(t)inner.push_back(r);}
  for(int a=0;a<(int)inner.size();a++)for(int z=a;z<(int)inner.size();z++)for(int h=z;h<(int)inner.size();h++){
   if(z==a&&h!=a)continue;vector<int>v={inner[a]};if(z!=a)v.push_back(inner[z]);if(h!=z)v.push_back(inner[h]);int r=0,g6=0;for(int x:v){r^=x;g6+=pc(x)==6;}if(g6>1||!(r==P||r==J||r==C||r==(C^Q)))continue;g[r].push_back({v,g6});
  }
  pNodes=realLeaves=trueSets=partitionCalls=forbSet=araw=0;Seen.clear();bool yes=false;
  for(auto pat:Pat){if(yes)break;
   for(auto&a:g[pat[0]]){if(yes)break;for(auto&b:g[pat[1]]){if(yes)break;if(pat[0]==pat[1]&&a.a>b.a)continue;for(auto&c:g[pat[2]])if(preGrp(a,b,c)){yes=true;break;}}}
  }
  if(yes)alive+=mu;
  printf("%d %d %d %d %lld %lld %lld %lld %lld %lld",ord,id,mu,int(yes),pNodes,araw,trueSets,realLeaves,forbSet,partitionCalls);
  if(yes)for(int j=0;j<7;j++){auto&x=V[A[j]][witness[j]];printf(" %03x:%03x:%03x",A[j],x.pos,x.neg);}puts("");fflush(stdout);
 }
 printf("TOTAL L=%d live=%d\n",total,alive);
}
