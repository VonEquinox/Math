#include "low_dark_pair_syndromes.h"
#include "q_pair_joint_capacity.h"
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
using namespace std;using B=bitset<768>;using LL=long long;const int P=15,Q=63,J=48,C=0x82c;
int pc(int x){return __builtin_popcount((unsigned)x);}int tabs[4096];
struct Form{B hit;int ty,pos,neg;};vector<Form> V[4096];B Pa[4096],DUO,TRI;vector<int> X;
struct Cov{B a,b,c,d;
 void add(const B&x){d|=c&x;c|=b&x;b|=a&x;a|=x;}
 bool okay()const{return (DUO&~b).none()&&(TRI&~c).none();}
};struct Basis{array<int,12>a{};int k=0;
 bool add(int x){for(int j=11;j>=0;j--)if(x>>j&1){if(a[j])x^=a[j];else{a[j]=x;k++;return true;}}return false;}
};
vector<int>R,inner;int b[12],A[7],RR,EG,NB,noduplicate=1;bool inE[4096];int nR,sz;LL pNodes,realLeaves,trueSets,partitionCalls,forbSet,araw;array<int,7>witness{};
vector<int> row_opts[7];Cov av[8];int choice[7];int possRows[7],tin[768],din[768],dcl[768],hmask,p2P=0;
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
  ldark::B DL[2],EL[2];B w2=DUO&~x.c,w3=DUO&x.c&~x.d;
  for(int i=w2._Find_first();i<768;i=w2._Find_next(i))DL[dcl[i]].set(din[i]);
  for(int i=w3._Find_first();i<768;i=w3._Find_next(i))EL[dcl[i]].set(din[i]);
  if(!ldark::low_pairs(DL[0],EL[0],DL[1],EL[1]))return false;
  qjoint::Mask T;for(int i=(TRI&~x.d)._Find_first();i<768;i=(TRI&~x.d)._Find_next(i))T.set(tin[i]);
  int wg=0,pass=0;for(int i=0;i<7;i++){auto&f=V[A[i]][choice[i]];wg+=!f.ty?246633:pc(A[i])==6?232132:232128;}
  if(!qjoint::exists(T,hmask,wg,pass))return false;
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
 if(p2P==2&&(TRI&Qc.c&~Qc.d).any())return false;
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
 if(impl_partition()){forbSet++;return false;}
 hmask=0;for(int x:A)hmask^=x;realLeaves++;return fit(0,0,{});
}

int std3[]={P,C,C^Q};
int max3[4096],max2[4096],capoptions[7];int mmax3[8][4096],mmax2[8][4096];
bool masks_std(int r){return r==P||r==C||r==(C^Q);}
bool fill(int at,int ne,int rare,int start,Basis B0,int m3,int m2,int stdcnt,int mode){
 pNodes++;
 if(at==7){
  if(B0.k!=RR||m3<768||m2<1024)return false;
  if(mode==3&&(ne<3||!stdcnt))return false;
  if(mode==3){Cov cov{};for(int r:A)cov.add(Pa[r]);if((TRI&~cov.d).none())return false;} // min4 is handled by its own structural branch
  return testG();
 }
 int left=7-at;if(B0.k+left<RR||m3+mmax3[left][start]<768||m2+mmax2[left][start]<1024)return false;
 if(mode==3){
   if(ne>EG-1)return false;
   if(ne+left<3)return false;
   if(!stdcnt){bool h=false;for(int j=start;j<(int)R.size();j++)if(inE[R[j]]&&masks_std(R[j]))h=true;if(!h)return false;}
 }
 for(int j=start;j<=int(R.size())-left;j++){int r=R[j],rf=(pc(r)==6);if(ne+inE[r]>EG-1||rare+rf>1)continue;Basis c=B0;bool inc=c.add(r);if(mode==4&&!inc)continue;bool ok=true;for(int k=0;k<at;k++)if(A[k]==r){ok=false;break;}if(!ok)continue;
  A[at]=r;if(fill(at+1,ne+inE[r],rare+rf,j+1,c,m3+max3[r],m2+max2[r],stdcnt+(inE[r]&&masks_std(r)),mode))return true;}
 return false;
}
struct Gr{vector<int>a;int ra,ine,m2,m3;};map<int,vector<Gr>> G;
int bits3[]={1,3,4,6};int targets[]={P,J,C,C^Q};int RRa;
bool grfill(int k,int at,int ne,int rare,int m3,int m2,Basis bs,const array<int,4>&gix,const Gr*last){
 if(k==4)return fill(at,ne,rare,0,bs,m3,m2,0,4);
 int v=gix[k];for(auto &q:G[targets[v]]){
  if(ne+q.ine>EG-1||rare+q.ra>1||at+(int)q.a.size()+(3-k)>7)continue;
  if(k&&gix[k-1]==v&&last->a>q.a)continue;
  Basis c=bs;bool ok=true;int deep=at;for(int i=0;i<(int)q.a.size();i++){
   int x=q.a[i];if(any_of(A,A+at,[&](int z){return z==x;})){ok=false;break;}
   if(i+1<(int)q.a.size()&&!c.add(x)){ok=false;break;}A[deep++]=x;
  }
  if(ok&&grfill(k+1,deep,ne+q.ine,rare+q.ra,m3+q.m3,m2+q.m2,c,gix,&q))return true;
 }
 return false;
}
void buildgrp(int k,int next,int s,int ra,int ine,int m2,int m3,vector<int>&g){
 if(k){
  if(s==P||s==J||s==C||s==(C^Q))G[s].push_back({g,ra,ine,m2,m3});
  if(k==4)return;
 }
 for(int i=next;i<(int)R.size();i++){
  int x=R[i],ar=(pc(x)==6);if(ar+ra>1||ine+inE[x]>EG-1)continue;
  g.push_back(x);buildgrp(k+1,i+1,s^x,ra+ar,ine+inE[x],m2+max2[x],m3+max3[x],g);g.pop_back();}
}
bool rank6four(){
 vector<int> v;G.clear();buildgrp(0,0,0,0,0,0,0,v);Basis bb;bb.add(P);bb.add(Q);bb.add(C);
 for(int i=0;i<4;i++)for(int j=i;j<4;j++)for(int k=j;k<4;k++)for(int l=k;l<4;l++){
  array<int,4>q={i,j,k,l};int a=0,b=0;for(int x:q){a+=pc(bits3[x]&3)&1;b+=pc(bits3[x]&7)&1;}
  if(a<2||b<2)continue;
  if(grfill(0,0,0,0,0,0,bb,q,nullptr))return true;
 }
 return false;
}
bool broad(){
 Basis bb;bb.add(P);bb.add(Q);bb.add(C);
 return fill(0,0,0,0,bb,0,0,0,0);
}
bool rank6three(){
 if(EG<4)return false;
 // The forced three pure groups contribute 3 or 4 graphical rows, with a singleton original P,C, or C+Q among them.
 vector<int> E;for(int r:R)if(inE[r])E.push_back(r);if(E.size()<3||none_of(E.begin(),E.end(),masks_std))return false;
 Basis bb;bb.add(P);bb.add(Q);bb.add(C);
 return fill(0,0,0,0,bb,0,0,0,3);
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

int main(int ac,char**av){assert(ac==3||ac==5);int lo=ac==5?atoi(av[3]):0,hi=ac==5?atoi(av[4]):1000000,which=0;
 qjoint::init(av[2]);ldark::init();allopts();int ni=0,tt[2]={};
 for(int i=0;i<768;i++)if(TRI[i]){assert(qjoint::X[ni]==X[i]);tin[i]=ni++;}
 else{int j=pc(X[i]&C)&1;dcl[i]=j;assert(ldark::X[j][tt[j]]==X[i]);din[i]=tt[j]++;}
 assert(ni==256&&tt[0]==256&&tt[1]==256);
 ifstream f(av[1]);int id,mu,k,total=0,alive=0;
 for(int r=1;r<4096;r++)if(pc(r)==4||pc(r)==6){
  for(auto&q:V[r]){max2[r]=max(max2[r],int((q.hit&DUO).count()));max3[r]=max(max3[r],int((q.hit&TRI).count()));}
 }
 for(int ord=0;f>>id>>mu>>RR>>EG>>k;ord++){
  NB=12-EG;p2P=0;for(int j=0;j<NB;j++){f>>b[j];p2P+=pc(b[j]&P)&1;}R.resize(k);for(int&r:R)f>>r;if(ord<lo||ord>=hi||(which&&which!=RR))continue;
  total+=mu;inner.clear();for(int r:R)inE[r]=all_of(b,b+NB,[&](int a){return !(pc(a&r)&1);});
  for(int j=k;j>=0;j--)for(int l=1;l<=7;l++){
   mmax3[l][j]=j==k?-100000:max(mmax3[l][j+1],max3[R[j]]+mmax3[l-1][j+1]);
   mmax2[l][j]=j==k?-100000:max(mmax2[l][j+1],max2[R[j]]+mmax2[l-1][j+1]);
  }
  pNodes=realLeaves=trueSets=partitionCalls=forbSet=araw=0;Seen.clear();bool yes=false;
  if(RR<=5)yes=broad();
  else if(RR==6){yes=rank6four();if(!yes)yes=rank6three();}
  if(yes)alive+=mu;
  printf("%d %d %d %d %d %d %lld %lld %lld %lld %lld %lld",ord,id,mu,RR,EG,int(yes),pNodes,araw,trueSets,realLeaves,forbSet,partitionCalls);
  printf(" %lld",qjoint::ntest);if(yes)for(int j=0;j<7;j++){auto&x=V[A[j]][witness[j]];printf(" %03x:%03x:%03x",A[j],x.pos,x.neg);}puts("");fflush(stdout);
 }
 printf("TOTAL L=%d live=%d\n",total,alive);
}
