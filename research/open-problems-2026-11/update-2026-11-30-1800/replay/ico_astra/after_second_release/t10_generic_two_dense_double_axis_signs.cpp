/* Complete necessary sign profiles for exactly two common raw slots.
 * Gauge the two external projections to a positive diagonal and (1,t).
 *  t!=1: shear both external actual heights to zero. All comparisons are
 *         order among log magnitudes and their unit translates.
 *  t=1: retain second height zero or +-unit; heights use additive translates.
 * Only C/D slope compatibility on unoccupied intersection lines is relaxed.
 */
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>
using namespace std;
using H=int64_t;
using V=array<H,3>;
using A3=array<H,3>;
struct Row{array<int,3>a,b;};
struct Rel{int mask,type;};
struct P{int v,n;};
int sg(H x){return (x>0)-(x<0);}
int pc(unsigned x){return __builtin_popcount(x);}
int fst(unsigned x){return __builtin_ctz(x);}
V cr(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
H dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
constexpr int A=31,B=227,LOCAL=A|B,FULL=1023;
// A raws 2-4, B raws 5-7, the two common axis raws 0/1; A=31, B=227.
vector<array<int,3>> trip;
vector<array<int,4>> quad;
vector<int> normal;
vector<vector<int>> rs[7];
unordered_set<string> seen;
set<vector<int>> roles;
long long tested=0,accepted=0,halfs=0,raw=0,posit=0;
int maxN[3]={};
map<pair<int,int>,long long>hist;
int T0[10][10][10];
vector<Row> allocations(int m,bool log){
 const int N=log?2*m+1:m;
 vector<pair<int,array<int,3>>> combos;
 for(int a=0;a<N;a++)for(int b=a;b<N;b++)for(int c=b;c<N;c++){
  int id[3]={a,b,c},p=0;
  for(int i:id){
   if(log){int x=abs(i-m);if(x)p|=1<<(x-1);}
   else p|=1<<i;
  }
  combos.push_back({p,{a,b,c}});
 }
 vector<Row> out;
 for(auto&a:combos)for(auto&b:combos)if((a.first|b.first)==(1<<m)-1){
  out.push_back({a.second,b.second});
 }
 return out;
}
void full(const A3&hA,const A3&hB,V e){
 ++tested;
 array<V,10> R{{{0,0,1},{0,0,1},
   {1,0,hA[0]},{1,0,hA[1]},{1,0,hA[2]},
   {0,1,hB[0]},{0,1,hB[1]},{0,1,hB[2]},
   {1,1,0},e}};
 string s; s.reserve(trip.size());
 for(auto v:trip){
  auto [i,j,k]=v;int a=sg(dot(cr(R[i],R[j]),R[k]));
  s.push_back(char(a+1));
  T0[i][j][k]=a;T0[j][k][i]=a;T0[k][i][j]=a;
  T0[j][i][k]=-a;T0[i][k][j]=-a;T0[k][j][i]=-a;
 }
 if(!seen.insert(move(s)).second)return;
 ++accepted;
 set<pair<int,int>> pp;
 set<pair<int,int>> sa;
 vector<Rel> C;
 int tri=0;bool ax0[10][10]{};
 for(int i=0;i<10;i++){
  int axis=1<<i;
  for(int j=0;j<10;j++)if(i!=j){
   int pos=0,neg=0;
   for(int k=0;k<10;k++){
    const int z=T0[i][j][k];
    if(z>0)pos|=1<<k;else if(z<0)neg|=1<<k;
   }
   int d=pos|neg;
   if(!d){
    axis|=1<<j;ax0[i][j]=true;
    if(i<j)C.push_back({(1<<i)|(1<<j),1<<i});
    continue;
   }
   if(pc(d)<5)return;
   pp.insert(minmax(pos,neg));
   if((d&3)==3)sa.insert({FULL^d,2});
  }
  if(!(axis&3)&&pc(axis)>=2)sa.insert({axis,1});
  if(pc(axis)>3)return;
  if(pc(axis)==3&&fst(axis)==i&&++tri>1)return;
 }
 vector<pair<int,int>> H0(sa.begin(),sa.end());
 vector<pair<int,int>> smalls;
 for(auto a:H0)for(auto b:H0){
  if((a.first&b.first&LOCAL)!=0)continue;
  if(a.first==b.first&&(a.second==2||b.second==2))continue;
  smalls.push_back({a.first,b.first});
 }
 if(smalls.empty())return;
 for(auto v:trip){
  auto[i,j,k]=v;
  if(T0[i][j][k]||ax0[i][j]||ax0[i][k]||ax0[j][k])continue;
  int w=0;while(w<10&&!T0[i][j][w])++w;assert(w<10);
  int p=T0[j][k][w],q=T0[k][i][w],r=T0[i][j][w];assert(p&&q&&r);
  C.push_back({(1<<i)|(1<<j)|(1<<k),((p<0)?1<<i:0)|((q<0)?1<<j:0)|((r<0)?1<<k:0)});
 }
 for(auto v:quad){
  auto[i,j,k,l]=v;int p=T0[j][k][l],q=-T0[i][k][l],r=T0[i][j][l],s=-T0[i][j][k];
  if(p&&q&&r&&s)C.push_back({(1<<i)|(1<<j)|(1<<k)|(1<<l),((p<0)?1<<i:0)|((q<0)?1<<j:0)|((r<0)?1<<k:0)|((s<0)?1<<l:0)});
 }
 for(int t:normal){
  bool side=true;
  for(auto [p,n]:pp){
   int z=pc((p&~t)|(n&t));
   if(z<2||pc(p|n)-z<2){side=false;break;}
  }
  if(!side)continue;
  ++halfs;
  vector<int> L;int cA=0,cB=0,cU=0;
  for(auto q:C){
   int v=t&q.mask;
   if(v!=q.type&&(v^q.mask)!=q.type)continue;
   L.push_back(q.mask);
   bool a=(q.mask&A)==q.mask,b=(q.mask&B)==q.mask;
   cA+=a;cB+=b;cU+=a||b;
  }
  if(cA<3||cB<3)continue;
  assert(cA<=4&&cB<=4);
  ++raw;
  int globalcap=min(5,cA+1)+min(5,cB+1);
  int n=L.size();
  // 6 or fewer balanced local forms including b cannot receive 8 natives:
  // by exact physical atlas all 6-shape capacities <=7.
  if(cU<6)continue;
  if(n<19)continue;
  sort(L.begin(),L.end());
  for(auto [x,y]:smalls){
   int p=0,q=0;
   for(int l:L){p+=(l&x)==l;q+=(l&y)==l;}
   if(!p||!q)continue;
   if(x>y){
    // Keep both orderings for 1+2; order doesn't matter when both singleton.
   }
   for(int tt=1;tt<=2;tt++){
    if(q<tt||globalcap+1+tt<11||(tt==1&&x>y))continue;
    maxN[tt]=max(maxN[tt],n);
    ++posit;hist[{tt,n}]++;
    vector<int> Z{tt,n,A,B,x,y};Z.insert(Z.end(),L.begin(),L.end());roles.insert(move(Z));
   }
  }
 }
}
int main(int argc,char** argv){
 assert(argc==3);string mode=argv[1],file=argv[2];ifstream in(file);assert(in.good());string line;
 while(getline(in,line)){
  istringstream I(line);int m,x;I>>m;assert(0<=m&&m<=6);
  vector<int>u;while(I>>x)u.push_back(x);
  assert((int)u.size()==m);rs[m].push_back(u);
 }
 for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++){
  trip.push_back({i,j,k});
  for(int l=k+1;l<10;l++)quad.push_back({i,j,k,l});
 }
 for(int a=1;a<=6;a++)for(int b=1;b<=6;b++)for(int ax:{0,1})for(int z:{0,1}){
  int sign=(a<<2)|(b<<5)|ax|(z<<9);
  normal.push_back(sign);
 }
 bool log=mode=="pos"||mode=="neg"||mode=="wall";
 assert(log||mode=="add"||mode=="zero");
 for(int m=(log?0:1);m<=6;m++){
  const auto q=allocations(m,log);
  long long T=1LL<<(m+1);
  const auto& VV=rs[m];
  for(unsigned j=0;j<VV.size();j++){
   if((mode=="wall"||mode=="zero")&&j)break;
   const auto& X=VV[j];
   vector<H> val;
   if(log){
    for(int k=m-1;k>=0;k--)val.push_back(-(1LL<<X[k]));
    val.push_back(0);
    for(int k=0;k<m;k++)val.push_back(1LL<<X[k]);
   }else for(int x:X)val.push_back(x);
   for(const auto& l:q){
    A3 a,b;for(int i=0;i<3;i++){a[i]=val[l.a[i]];b[i]=log?val[l.b[i]]:-val[l.b[i]];}
    if(mode=="pos")full(a,b,{1,T,0});
    else if(mode=="neg")full(a,b,{1,-T,0});
    else if(mode=="wall")full(a,b,{1,-1,0});
    else if(mode=="zero")full(a,b,{1,1,0});
    else{full(a,b,{1,1,m+1});full(a,b,{1,1,-(m+1)});}
   }
  }
  cerr<<"mode "<<mode<<" levels "<<m<<" directed templates "<<tested<<" chirotope "<<accepted<<" side "<<halfs<<" dense "<<raw<<" used "<<posit<<" kept "<<roles.size()<<'\n';
 }
 cerr<<"maximum retained N "<<maxN[1]<<","<<maxN[2]<<'\n';
 for(auto [k,n]:hist)cerr<<k.first<<':'<<k.second<<'='<<n<<' ';cerr<<'\n';
 cout<<'[';bool first=true;for(const auto&a:roles){
  if(!first)cout<<',';first=false;cout<<'[';
  for(unsigned j=0;j<a.size();j++){if(j)cout<<',';cout<<a[j];}
  cout<<']';
 }
 cout<<"]\n";
}
