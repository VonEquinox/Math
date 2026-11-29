#include "p0_high_second_necessary.h"
#include "p0_actual_joint_price.h"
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
struct Form{B hit;int ty,pos,neg;};vector<Form> V[4096];B Pa[4096],DUO,ONE,LIGHT;vector<int> X;twinlow::Solver LOW;pxlo::Solver HP0;actual_low::Solver REAL;p0joint::P0 FULL;string BANK;
struct Cov{B a,b,c,d;
 void add(const B&x){d|=c&x;c|=b&x;b|=a&x;a|=x;}
 bool okay()const{return (DUO&~b).none()&&(ONE&~a).none();}
};struct Basis{array<int,12>a{};int k=0;
 bool add(int x){for(int j=11;j>=0;j--)if(x>>j&1){if(a[j])x^=a[j];else{a[j]=x;k++;return true;}}return false;}
};
vector<int>R,inner;int b[12],A[7],ED,NB,capG;bool inE[4096];int nR,sz,WR;B transfer[7][7];LL pNodes,realLeaves,trueSets,partitionCalls,forbSet,araw;array<int,7>witness{};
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
 std::array<int,7> pp,nn,as;
 for(int j=0;j<7;j++){auto&v=V[A[j]][choice[j]];pp[j]=v.pos;nn[j]=v.neg;as[j]=(v.ty&&pc(A[j])==4)?2:1;}
 int dm=0;
 for(int k=0;k<LOW.plen;k++)if(HP0.pass(pp,nn,as,LOW.Svars[k]))dm|=1<<k;
 if(!dm||!LOW.possible(T,U,dm))return false;
 FULL.good(pp,nn,as);
 int gw=0,gn=0;
 for(int j=0;j<7;j++){auto&v=V[A[j]][choice[j]];gw+=v.ty?(pc(A[j])==6?232132:232128):246633;gn+=pc(v.pos);}
 if(!REAL.pass(T,U,dm,gw,gn,[&](int S,const actual_low::True*const*x){return FULL.pass(S,x);}))return false;
  for(int i=0;i<7;i++)witness[i]=choice[i];return true;
 }
 // Per point add the forward union capacities of all still-unused row positions.
 auto y=x;y.d|=x.c&av[j].a;y.d|=x.b&av[j].b;y.c|=(x.b&av[j].a)|(x.a&av[j].b)|av[j].c;y.b|=(x.a&av[j].a)|av[j].b;y.a|=av[j].a;if(!y.okay())return false;
 int r=possRows[j];for(int o:row_opts[r]){auto &f=V[A[r]][o];if(f.ty&&rare)continue;bool bad=false;for(int i=0;i<j;i++){
  int w=possRows[i];if((transfer[w][r]&~(f.hit|V[A[w]][choice[w]].hit)).any()){bad=true;break;}}
  if(bad)continue;choice[r]=o;auto z=x;z.add(f.hit);if(fit(j+1,rare||f.ty,z))return true;}
 return false;
}
struct SevenKey{array<int,7>a;bool operator==(const SevenKey&b)const{return a==b.a;}};struct Hash{size_t operator()(const SevenKey&a)const{size_t f=0;for(int x:a.a)f=f*8191+x;return f;}};unordered_set<SevenKey,Hash> Seen;
bool testG(){
 SevenKey z;for(int i=0;i<7;i++)z.a[i]=A[i];sort(z.a.begin(),z.a.end());araw++;
 Cov Qc{};for(int i=0;i<7;i++)Qc.add(Pa[A[i]]);if(!Qc.okay()||(DUO&~Qc.c).any())return false;
 B tm=DUO&Qc.c&~Qc.d;
 for(int i=0;i<7;i++)for(int j=0;j<i;j++)transfer[i][j]=transfer[j][i]=tm&Pa[A[i]]&Pa[A[j]];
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
struct Mini{
 uint32_t m1=0,m2=0,m3=0;
 void add(uint32_t x){m3|=m2&x;m2|=m1&x;m1|=x;}
};
uint32_t MM[4096],DD,LLI;
Mini suffix[40];
int an[7],ibad[32][32][32];int max2[4096],max1[4096],ub2[8][40],ub1[8][40];
bool rawgood(Mini x,int st,int left){
 Mini t=suffix[st];
 uint32_t a=t.m1,b=left>=2?t.m2:0,c=left>=3?t.m3:0;
 if(left){
   x.m3|=(x.m2&a)|(x.m1&b)|c;x.m1|=a;
 }
 return !(DD&~x.m3)&&!(LLI&~x.m1);
}
bool fill(int at,int ne,int rare,int start,Basis bs,Mini x,int m2,int m1){
 pNodes++;
 if(bs.k+7-at<WR||!rawgood(x,start,7-at))return false;
 if(m2+ub2[7-at][start]<(int)(2*DUO.count())||m1+ub1[7-at][start]<(int)ONE.count())return false;
 if(at==7){if(bs.k!=WR)return false;return testG();}
 for(int j=start;j<=(int)R.size()-(7-at);j++){
   int r=R[j],ri=(pc(r)==6);if(rare+ri>1||ne+inE[r]>capG)continue;
   bool bad=false;for(int a=0;a<at;a++)for(int b=a+1;b<at;b++)if(ibad[an[a]][an[b]][j]){bad=true;break;}
   if(bad)continue;
   Basis b0=bs;b0.add(r);A[at]=r;an[at]=j;Mini y=x;y.add(MM[r]);
   if(fill(at+1,ne+inE[r],rare+ri,j+1,b0,y,m2+max2[r],m1+max1[r]))return true;
 }
 return false;
}
void compass(bool inside){
 Basis temp;vector<int>a;auto push=[&](int r){if(temp.add(r))a.push_back(r);};push(P);push(Q);for(int r:R)push(r);
 assert(temp.k==WR&&a.size()<=5);
 int xrep[32]={},nv=1<<WR;uint32_t seen=0;
 for(int x=0;x<2048;x++){int j=0;for(int k=0;k<WR;k++)j|=(pc(a[k]&x)&1)<<k;uint32_t b=uint32_t(1)<<j;
  if(seen&b)continue;seen|=b;xrep[j]=x;if(seen==uint32_t((uint64_t(1)<<nv)-1))break;
 }
 assert(seen==uint32_t((uint64_t(1)<<nv)-1));
 DD=LLI=0;for(int j=0;j<nv;j++){
  int x=xrep[j],p=pc(x&P)&1,q=pc(x&Q)&1,c=pc(x&C)&1;uint32_t b=uint32_t(1)<<j;
  if(p&&q)DD|=b;else if(p||(M==1&&q&&(c||!inside)))LLI|=b;
 }
 for(int r:R){MM[r]=0;for(int j=0;j<nv;j++)if(pc(r&xrep[j])&1)MM[r]|=uint32_t(1)<<j;}
 int k=R.size();suffix[k]={};
 for(int j=k-1;j>=0;j--){suffix[j]=suffix[j+1];suffix[j].add(MM[R[j]]);}
 for(int j=k;j>=0;j--)for(int q=1;q<=7;q++){
  ub2[q][j]=j==k?-100000:max(ub2[q][j+1],max2[R[j]]+ub2[q-1][j+1]);
  ub1[q][j]=j==k?-100000:max(ub1[q][j+1],max1[R[j]]+ub1[q-1][j+1]);
 }
 for(int i=0;i<k;i++)for(int j=i+1;j<k;j++)for(int l=j+1;l<k;l++){
  ibad[i][j][l]=0;int a=R[i],b=R[j],c=R[l],s=a|b|c,n=pc(s);
  if(n>6)continue;
  vector<int>v;for(int x=s;x;x&=x-1){int t=x&-x;v.push_back(int(bool(t&a))|int(bool(t&b))<<1|int(bool(t&c))<<2);}
  ibad[i][j][l]=p_search(v,n-3);
 }
}
void allopts(){
 for(int x=1;x<2048;x++){
  bool p=pc(x&P)&1,q=pc(x&Q)&1,c=pc(x&C)&1;if(!(p||(M==1&&q&&c)))continue;
  int i=X.size();if(p&&q)DUO.set(i);else {ONE.set(i);if(p)LIGHT.set(i);}X.push_back(x);
 }assert(X.size()==(M==1?1280:1024));LOW.init(P,Q,C,M,X);HP0.init(P,Q,C,M);REAL.init(P,Q,C,M,X,BANK);FULL.init(P,Q,C,M,REAL.X0);
 for(int r=1;r<4096;r++)if(pc(r)==4||pc(r)==6){
  for(int i=0;i<(int)X.size();i++)if(pc(r&X[i])&1)Pa[r].set(i);
  auto add=[&](int ty,int p,int q,int v){Form f{};f.ty=ty;f.pos=p;f.neg=q;for(int i=0;i<(int)X.size();i++)if(pc(X[i]&p)-v*pc(X[i]&q)==1)f.hit.set(i);max2[r]=max(max2[r],int((f.hit&DUO).count()));max1[r]=max(max1[r],int((f.hit&ONE).count()));V[r].push_back(f);};
  if(pc(r)==4){for(int n=1;n<4096;n*=2)if(r&n)add(0,r^n,n,1);else add(1,r,n,2);}
  else for(int n=r;n;n=(n-1)&r)if(pc(n)==2)add(1,r^n,n,1);
 }
}
int main(int ac,char**av){
 assert(ac==7);BANK=av[6];int lo=atoi(av[2]),hi=atoi(av[3]);C=strtol(av[4],nullptr,16);M=atoi(av[5]);assert(M==1||M==4);allopts();
 ifstream f(av[1]);int id,mu,k,total=0,alive=0,ci;
 for(int ord=0;f>>id>>mu>>WR>>ED>>k>>ci;ord++){
  NB=12-ED;capG=ED-1;assert(ED>=1&&ED<WR&&WR<=5);
  for(int i=0;i<NB;i++)f>>b[i];R.resize(k);for(int&r:R)f>>r;if(ord<lo||ord>=hi)continue;
  total+=mu;for(int r:R)inE[r]=all_of(b,b+NB,[&](int z){return !(pc(z&r)&1);});
  pNodes=realLeaves=trueSets=partitionCalls=forbSet=araw=0;
  compass(ci);Basis b0;b0.add(P);b0.add(Q);bool yes=fill(0,0,0,0,b0,{},0,0);
  if(yes)alive+=mu;
  printf("%d %d %d %d %lld %lld %lld %lld %lld %lld",ord,id,mu,int(yes),pNodes,araw,trueSets,realLeaves,forbSet,partitionCalls);
  if(yes)for(int j=0;j<7;j++){auto&x=V[A[j]][witness[j]];printf(" %03x:%03x:%03x",A[j],x.pos,x.neg);}puts("");fflush(stdout);
 }
 printf("TOTAL L=%d live=%d\n",total,alive);
}
