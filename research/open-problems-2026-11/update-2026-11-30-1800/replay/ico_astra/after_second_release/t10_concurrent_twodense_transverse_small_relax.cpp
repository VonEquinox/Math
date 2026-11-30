/* Two concurrent large classes, a true smaller concurrent class, and a
 * transverse class of two reverse arcs. Initial m=3 complete NECESSARY
 * masks from signed heights of all quotient positive circuits, allowing
 * arbitrary signs when a circuit contains opposite actual raw heights. */
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
int pc(unsigned x){return __builtin_popcount(x);}
int fst(unsigned x){return __builtin_ctz(x);}
int sg(int x){return (x>0)-(x<0);}
int m,L,Q,al[8],dir[8],num[8],ax,d0,d1,zero,maskA,maskB,trans;
vector<int>cf;
vector<pair<int,int>> newext;
map<pair<int,int>,long long>hist;
set<vector<int>> choices;
long long base=0,signs=0,lower=0,passed=0;
int maxn[4]={};
int det(int i,int j){return (al[j]>al[i]?1:al[j]<al[i]?-1:0)*dir[i]*dir[j];}
void qcir(){
 cf.clear();newext.clear();
 for(int i=0;i<Q;i++)for(int j=i+1;j<Q;j++){
  if(al[i]==al[j]&&dir[i]!=dir[j])cf.push_back((1<<i)|(1<<j));
  for(int k=j+1;k<Q;k++)if(sg(det(i,j))&&sg(det(i,j))==sg(det(j,k))&&sg(det(j,k))==sg(det(k,i)))
   cf.push_back((1<<i)|(1<<j)|(1<<k));
 }
 for(int I=0;I<(1<<Q);I++)if(pc(I)==3||pc(I)==4){
  int r=1;
  for(int u=I;u;u&=u-1)if(al[fst(u)]!=al[fst(I)])r=2;
  if(pc(I)!=r+2)continue;
  int x=-1,y=-1,k=0;
  for(int i=0;i<(int)cf.size();i++)if((I&cf[i])==cf[i]){
   if(!k)x=i;
   if(k==1)y=i;
   k++;
  }
  if(k==2&&(cf[x]|cf[y])==I)newext.push_back({x,y});
 }
}
void eval(const vector<int>&s){
 ++signs;
 const int base=(1<<m)-1;
 vector<int>C;
 for(int i=0;i<ax;i++)for(int j=ax;j<m;j++)C.push_back((1<<i)|(1<<j));
 for(int i=0;i<(int)cf.size();i++){
  int w=cf[i]<<m;
  if(!s[i])C.push_back(w);
  else if(s[i]<0)for(int j=0;j<ax;j++)C.push_back(w|(1<<j));
  else for(int j=ax;j<m;j++)C.push_back(w|(1<<j));
 }
 for(auto[i,j]:newext)if(s[i]*s[j]==-1)C.push_back((cf[i]|cf[j])<<m);
 int shA=0,shB=0,shT=0,wholeD=0;
 for(int i:C){bool a=(i&maskA)==i,b=(i&maskB)==i;shA+=a;shB+=b;shT+=(i&trans)==i;wholeD+=a||b;}
 if(min(shA,shB)<3||shT<2)return;
 ++lower;
 if(C.size()<19)return;
 sort(C.begin(),C.end());assert(adjacent_find(C.begin(),C.end())==C.end());
 for(int j=-1;j<L;j++){
  if(j==d0||j==d1)continue;
  int M=base;
  for(int k=0;k<Q;k++)if(al[k]==j)M|=1<<(k+m);
  int S=0,smallUnion=0,total=0;
  for(int c:C){
   bool e=(c&M)==c,t=(c&trans)==c,a=(c&maskA)==c,b=(c&maskB)==c;
   S+=e;smallUnion+=e||t;total+=e||t||a||b;
  }
  if(!S||total<7)continue; // plus b; seven forms never get 11 (all true slope graphs).
  for(int n=1;n<=2;n++){
   if(S<n||min(5,shA+1)+min(5,shB+1)<9-n)continue;
   // Any five forms give <=5 targets; six forms <=7 across the actual atlas.
   if(wholeD+1<=5)continue;
   if(n==1&&wholeD+1<=6)continue;
   if(n==1&&smallUnion<=2)continue; // b + two shapes true slice <=2 natives.
   if(n==2&&smallUnion<=3)continue; // b + 3 shapes: 4 would require C4 containing reverse pair.
   vector<int>X{n,(int)C.size(),maskA,maskB,M,trans};
   X.insert(X.end(),C.begin(),C.end());choices.insert(move(X));
   maxn[n]=max(maxn[n],(int)C.size());hist[{n,(int)C.size()}]++;passed++;
  }
 }
}
void supports(vector<int>&S,const vector<int>&W,int i){
 if(i==(int)W.size()){eval(S);return;}
 for(int h=-1;h<=1;h++){S[W[i]]=h;supports(S,W,i+1);}
}
void oriented(int a,int k){
 if(a<L){
  int st=(a==d0||a==d1);
  for(int p=st;p<=num[a]-st;p++){
    for(int j=0;j<num[a];j++){al[k+j]=a;dir[k+j]=j<p?1:-1;}
    oriented(a+1,k+num[a]);
  }
  return;
 }
 assert(k==Q);qcir();
 maskA=maskB=(1<<m)-1;
 for(int j=0;j<Q;j++){if(al[j]==d0)maskA|=1<<(m+j);if(al[j]==d1)maskB|=1<<(m+j);}
 for(zero=0;zero<(1<<Q);zero++)if(pc(zero)==4||pc(zero)==5){
  trans=zero<<m;
  int ct=0;for(int x:cf)ct+=(x&zero)==x;
  if(ct<2)continue;
  int O=(1<<Q)-1-zero;
  for(int p=O;;p=(p-1)&O){
   int n=O^p;
   if(min(ax+pc(p),m-ax+pc(n))>=2){
    ++base;
    vector<int>U(cf.size()),V;
    for(unsigned i=0;i<cf.size();i++){
     bool s=cf[i]&p,t=cf[i]&n;
     if(s&&t)V.push_back(i);
     else U[i]=s-t;
    }
    supports(U,V,0);
   }
   if(!p)break;
  }
 }
}
void comp(int left,vector<int>&v){
 if(!left){
  d0=0;
  for(d1=1;d1<=(int)v.size()+1;d1++){
   L=v.size()+2;
   int j=0;for(int i=0;i<L;i++)num[i]=i==d0||i==d1?5-m:v[j++];
   oriented(0,0);
  }
  return;
 }
 for(int k=1;k<=min(left,5-m);k++){v.push_back(k);comp(left-k,v);v.pop_back();}
}
int main(int argc,char**argv){
 assert(argc==2);m=atoi(argv[1]);assert(m==2||m==3);Q=10-m;
 for(ax=0;ax<=m;ax++){
  vector<int>V;comp(Q-2*(5-m),V);
  cerr<<"axis raw "<<m<<" pos raw "<<ax<<" signs "<<signs<<" base "<<base<<" lower "<<lower<<" templates "<<choices.size()<<" literal upper "<<maxn[1]<<","<<maxn[2]<<"\n";
 }
 cerr<<"active N distribution ";for(auto [k,v]:hist)cerr<<k.first<<":"<<k.second<<":"<<v<<" ";cerr<<"\n";
 cout<<"[";bool first=true;
 for(auto&V:choices){if(!first)cout<<",";first=false;cout<<"[";for(unsigned j=0;j<V.size();j++){if(j)cout<<",";cout<<V[j];}cout<<"]";}
 cout<<"]\n";
}
