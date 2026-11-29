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
 SevenKey z;for(int i=0;i<7;i++)z.a[i]=A[i];sort(z.a.begin(),z.a.end());araw++;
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
using U=__uint128_t;
vector<pair<U,int>>obs;vector<int> twhere[128];int ctr[8192],degs[12],needlabel[12],minD[129][12],selMask;
long long graphSets,cuts;
using Small=__uint128_t;
Small Pge[4096],GD,GL,GC1;int nt;
struct GOpt{Small full;array<unsigned char,128> prices;bool rare;};vector<GOpt> OO[4096];
bool graphfit(){
 Small a=0,b0=0,c=0;
 for(int i=0;i<7;i++){Small r=Pge[A[i]];c|=b0&r;b0|=a&r;a|=r;}
 if((GD&~b0)||(GL&~a))return false;
 Small d=GD&~c;
 if(nt>=3||(nt==2&&(d&GC1)&&(d&~GC1)))return false;
 Small fixed=d|(GL&~b0);
 int req[128]={},future[8][128]={};
 for(int t=0;t<128;t++)req[t]=(GD>>t&1)?8:(GL>>t&1)?4:0;
 const GOpt* V[7][32];int N[7]={};
 for(int j=6;j>=0;j--){
  int r=A[j];int cap[128]={};
  for(auto&u:OO[r])if((fixed&Pge[r]&~u.full)==0){
   assert(N[j]<32);V[j][N[j]++]=&u;
   for(int t=0;t<128;t++)cap[t]=max(cap[t],int(u.prices[t]));
  }
  if(!N[j])return false;
  for(int t=0;t<128;t++)future[j][t]=future[j+1][t]+cap[t];
 }
 int got[128]={};
 auto go=[&](auto&&go,int j,int rare)->bool{
  for(int t=0;t<128;t++)if(got[t]+future[j][t]<req[t])return false;
  if(j==7)return true;
  for(int k=0;k<N[j];k++){
   const auto&v=*V[j][k];if(v.rare&&rare)continue;
   for(int t=0;t<128;t++)got[t]+=v.prices[t];
   if(go(go,j+1,rare||v.rare))return true;
   for(int t=0;t<128;t++)got[t]-=v.prices[t];
  }
  return false;
 };
 return go(go,0,0);
}
void prepgraph(){
 int rest=0;nt=0;for(int j=0;j<NB;j++){rest|=b[j]^(b[j]&-b[j]);nt+=(pc(b[j])==1);}
 assert(pc(rest)==7);
 int X0[128],n=0;
 for(int x=rest;;x=(x-1)&rest){X0[n++]=x;if(!x)break;}
 assert(n==128);
 GD=GL=GC1=0;
 for(int i=0;i<128;i++){int x=X0[i],p=pc(x&P)&1,q=pc(x&Q)&1,c=pc(x&C)&1;Small z=Small(1)<<i;
  if(p&&q)GD|=z;else if(p||(M==1&&q&&c))GL|=z;
  if(c)GC1|=z;
 }
 for(int r:inner){
  Pge[r]=0;for(int i=0;i<128;i++)if(pc(r&X0[i])&1)Pge[r]|=Small(1)<<i;
  OO[r].clear();
  for(auto&a:V[r]){
   GOpt u{};u.rare=a.ty;
   for(int i=0;i<128;i++){
    int x=X0[i],s[3]={},k=0;int vv=(a.ty==1&&pc(r)==4)?2:1;
    for(int j=0;j<NB;j++){int b0=b[j],p=a.pos&b0,q=a.neg&b0;
     int d=pc(p)-vv*pc(q)-2*(pc(p&x)-vv*pc(q&x));
     if(d){assert(k<3);s[k++]=abs(d);}
    }
    if(!k){u.prices[i]=4;u.full|=Small(1)<<i;}
    else if(k==2&&s[0]==s[1])u.prices[i]=2;
    else if(k==3){sort(s,s+3);if(s[0]+s[1]==s[2])u.prices[i]=1;}
   }
   OO[r].push_back(u);
  }
 }
}

void parts(int left,vector<int>&x,vector<vector<int>>&ret){
 if(!left){ret.push_back(x);return;}
 int lb=left&-left;for(int q=left;q;q=(q-1)&left)if(q&lb){x.push_back(q);parts(left^q,x,ret);x.pop_back();}
}
void tests(int at,vector<int>&P0,const vector<vector<int>>*spl){
 if(at==NB){
  int d=12-P0.size();if(d==0||d>6)return;
  U u=0;for(int j=0;j<(int)inner.size();j++)if(all_of(P0.begin(),P0.end(),[&](int b){return !(pc(b&inner[j])&1);}))u|=U(1)<<j;
  int cap=d-1;
  if(d==6){cap=6;for(int b1:P0)if((pc(P&b1)&1)||(pc(Q&b1)&1)||(pc(C&b1)&1)){cap=5;break;}}
  if(__builtin_popcountll((uint64_t)u)+__builtin_popcountll((uint64_t)(u>>64))>cap)obs.emplace_back(u,cap);
  return;
 }
 for(const auto&w:spl[at]){int k=P0.size();P0.insert(P0.end(),w.begin(),w.end());tests(at+1,P0,spl);P0.resize(k);}
}
bool select6(int at,int start,int rare,unsigned phys,Basis bs){
 pNodes++;
 int deficit=0;for(int t=0;t<12;t++)if(phys>>t&1)deficit+=max(0,needlabel[t]-degs[t]);
 if(deficit>4*(7-at)+(rare?0:2))return false;
 for(int t=0;t<12;t++)if(phys>>t&1&&degs[t]+minD[start][t]<needlabel[t])return false;
 if(bs.k+7-at<7)return false;
 if(at==7){assert(bs.k==7);graphSets++;if(!graphfit())return false;return testG();}
 if(7-at==1)for(int t=0;t<12;t++)if((phys>>t&1)&&degs[t]<needlabel[t]-1)return false;
 for(int j=start;j<=(int)inner.size()-(7-at);j++){
  int r=inner[j],is=(pc(r)==6);if(is+rare>1)continue;
  bool ok=true;for(int t:twhere[j])if(ctr[t]>=obs[t].second){ok=false;break;}
  if(!ok){cuts++;continue;} 
  Basis sb=bs;sb.add(r);A[at]=r;
  for(int t:twhere[j])ctr[t]++;
  for(int q=r;q;q&=q-1)degs[__builtin_ctz(q)]++;
  if(select6(at+1,j+1,rare,phys,sb))return true;
  for(int q=r;q;q&=q-1)degs[__builtin_ctz(q)]--;
  for(int t:twhere[j])ctr[t]--;
 }
 return false;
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
int main(int ac,char**av){
 assert(ac==6);int lo=atoi(av[2]),hi=atoi(av[3]);C=strtol(av[4],nullptr,16);M=atoi(av[5]);assert(M==1||M==4);allopts();ifstream f(av[1]);
 int id,mu,k,total=0,alive=0;
 for(int ord=0;f>>id>>mu>>ED>>k;ord++){
  assert(ED==7);NB=5;capG=7;for(int i=0;i<NB;i++)f>>b[i];R.resize(k);for(int&r:R)f>>r;if(ord<lo||ord>=hi)continue;
  if(any_of(b,b+NB,[&](int s){return pc(s&C)&1;}))continue;
  total+=mu;inner.clear();fill_n(inE,4096,false);unsigned phys=0;
  for(int i=0;i<NB;i++)if(pc(b[i])>1)phys|=b[i];
  for(int r:R)if(all_of(b,b+NB,[&](int d){return !(pc(r&d)&1);})){inE[r]=true;inner.push_back(r);}
  assert(inner.size()<128);
  sort(inner.begin(),inner.end());prepgraph();
  obs.clear();vector<vector<int>>P0[5];vector<int>u;for(int j=0;j<5;j++)parts(b[j],u,P0[j]);tests(0,u,P0);
  sort(obs.begin(),obs.end());obs.erase(unique(obs.begin(),obs.end()),obs.end());assert(obs.size()<8192);
  for(int j=0;j<(int)inner.size();j++){auto&v=twhere[j];v.clear();for(int k=0;k<(int)obs.size();k++)if(obs[k].first>>j&1)v.push_back(k);}
  fill_n(ctr,obs.size(),0);fill_n(degs,12,0);for(int i=0;i<12;i++)needlabel[i]=1+((P|Q|C)>>i&1);
  for(int t=0;t<12;t++)minD[inner.size()][t]=0;
  for(int j=(int)inner.size()-1;j>=0;j--)for(int t=0;t<12;t++)minD[j][t]=minD[j+1][t]+(inner[j]>>t&1);
  pNodes=realLeaves=trueSets=partitionCalls=forbSet=araw=graphSets=cuts=0;Seen.clear();Basis bs;bs.add(P);bs.add(Q);
  bool yes=select6(0,0,0,phys,bs);alive+=yes*mu;
  printf("%d %d %d %d %lld %lld %lld %lld %lld %lld %lld %lld %zu",ord,id,mu,int(yes),pNodes,graphSets,araw,trueSets,realLeaves,forbSet,partitionCalls,cuts,obs.size());
  if(yes)for(int j=0;j<7;j++){auto&x=V[A[j]][witness[j]];printf(" %03x:%03x:%03x",A[j],x.pos,x.neg);}puts("");fflush(stdout);
 }
 printf("TOTAL L=%d live=%d\n",total,alive);
}
