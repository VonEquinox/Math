/* Necessary exact signs with one common raw between the two 5-slot large
 * planes. External raw E fixes quotient gauges E=(1,1,0). Remaining true
 * 3x3 minors depend only on merged order of a_i and -b_j. */
#include <algorithm>
#include <cassert>
#include <array>
#include <iostream>
#include <map>
#include <set>
#include <vector>
#include <numeric>
using namespace std;using V=array<int,3>;
int pc(unsigned a){return __builtin_popcount(a);}
V cr(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
int dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
int sg(int q){return (q>0)-(q<0);}
void cir(const vector<V>&R,vector<int>&C){
 int n=R.size();
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
  V a=R[i],b=R[j],q=cr(a,b);int d=0;while(d<3&&!q[d])d++;
  if(d==3){if(dot(a,b)<0)C.push_back((1<<i)|(1<<j));continue;}
  for(int k=j+1;k<n;k++){
   V c=R[k];int t=dot(q,c);
   if(!t&&sg(q[d])==sg(cr(b,c)[d])&&sg(q[d])==sg(cr(c,a)[d]))C.push_back((1<<i)|(1<<j)|(1<<k));
   for(int l=k+1;l<n;l++){
    V e=R[l];
    int q0=sg(dot(cr(b,c),e)),q1=-sg(dot(cr(a,c),e)),q2=sg(dot(q,e)),q3=-sg(t);
    if(q0&&q0==q1&&q1==q2&&q2==q3)C.push_back((1<<i)|(1<<j)|(1<<k)|(1<<l));
   }
  }
 }
}
struct Group{vector<int>m,p;int c;};
vector<Group> all[2];
void orient(vector<int>&A,vector<int>&B,int p,int pmax,int side){
 int i=B.size();
 if(i==(int)A.size()){
  if(p<1||p>2)return;
  vector<V>R{{0,0,1}};
  for(int j=0;j<i;j++)for(int k=0;k<A[j];k++){
   int s=(k<B[j]?1:-1);
   R.push_back(side==0?V{s,0,s*j}:V{0,s,-s*j});
  }
  vector<int>C;cir(R,C);
  if(C.size()>=3)all[side].push_back({A,B,(int)C.size()});
  return;
 }
 for(int k=0;k<=A[i];k++){
  B.push_back(k);orient(A,B,p+k,pmax,side);B.pop_back();
 }
}
void make(int n,vector<int>&A){
 if(!n){
  vector<int>B;for(int i=0;i<2;i++)orient(A,B,0,0,i);return;
 }
 for(int k=1;k<=min(n,3);k++){A.push_back(k);make(n-k,A);A.pop_back();}
}
struct Small{int a,b,r,n;};
set<vector<int>>out;
int maxN[3]={};
long long checks=0,halfs=0,kept=0;
map<pair<int,int>,long long> counts;
void full(const Group&A,const Group&B,const vector<int>&a,const vector<int>&b){
 checks++;
 vector<V>R{{0,0,1}};int at=1;
 vector<int>maskA,maskB;
 for(int i=0;i<(int)a.size();i++){
  int q=0;for(int j=0;j<A.m[i];j++){
   int s=j<A.p[i]?1:-1;
   R.push_back({s,0,s*a[i]});q|=1<<(at++);
  }
  maskA.push_back(q);
 }
 for(int i=0;i<(int)b.size();i++){
  int q=0;for(int j=0;j<B.m[i];j++){
   int s=j<B.p[i]?1:-1;
   R.push_back({0,s,-s*b[i]});q|=1<<(at++);
  }
  maskB.push_back(q);
 }
 R.push_back({1,1,0});assert(R.size()==10);
 for(int i=0;i<10;i++)for(int j=i+1;j<10;j++){
  V z=cr(R[i],R[j]);if(!z[0]&&!z[1]&&!z[2])continue;
  int p=0,m=0;for(auto v:R){int t=dot(z,v);p+=t>0;m+=t<0;}
  if(p+m<5||min(p,m)<2)return;
 }
 ++halfs;
 vector<int>C;cir(R,C);
 int N=C.size();
 vector<Small>S;
 for(int i=-1;i<(int)a.size();i++)for(int j=-1;j<(int)b.size();j++){
  bool can=false,must=false;
  if(i>=0&&j>=0){can=must=(a[i]==b[j]);}
  else if(i>=0)can=find(b.begin(),b.end(),a[i])==b.end();
  else if(j>=0)can=find(a.begin(),a.end(),b[j])==a.end();
  else can=true;
  for(int p=must;p<=can;p++){
   int sh=0,r=(i>=0?maskA[i]:0)|(j>=0?maskB[j]:0)|(p?1<<9:0);
   for(int k:C)sh+=(k&r)==k;
   if(sh)S.push_back({i,j,r,sh});
  }
 }
 int cap=min(5,A.c+1)+min(5,B.c+1);
 for(auto x:S)for(auto y:S){
  if((x.a>=0&&x.a==y.a)||(x.b>=0&&x.b==y.b))continue;
  for(int ysz=1;ysz<=2;ysz++){
   if(y.n<ysz||cap+ysz+1<11)continue;
   maxN[ysz]=max(maxN[ysz],N);
   if(N<19)continue;
   counts[{ysz,N}]++;
   vector<int>u{ysz,N,31,(31<<4)&~30,x.r,y.r};
   // slot 0 belongs to both large kernels; B outside is slots 5..8.
   u[3]=481;
   assert(pc(u[2])==5&&pc(u[3])==5);
   sort(C.begin(),C.end());u.insert(u.end(),C.begin(),C.end());
   out.insert(move(u));++kept;
  }
 }
}
void inter(const Group&A,const Group&B,vector<int>&a,vector<int>&b,int j){
 bool U=a.size()<A.m.size(),V=b.size()<B.m.size();
 if(!U&&!V){full(A,B,a,b);return;}
 if(U){a.push_back(j);inter(A,B,a,b,j+1);a.pop_back();}
 if(V){b.push_back(j);inter(A,B,a,b,j+1);b.pop_back();}
 if(U&&V){a.push_back(j);b.push_back(j);inter(A,B,a,b,j+1);a.pop_back();b.pop_back();}
}
int main(){
 vector<int>A;make(4,A);cerr<<"monotone dense types "<<all[0].size()<<","<<all[1].size()<<"\n";
 for(auto&a:all[0])for(auto&b:all[1]){
  if(count(a.m.begin(),a.m.end(),3)+count(b.m.begin(),b.m.end(),3)>1)continue;
  vector<int>p,q;inter(a,b,p,q,0);
 }
 cerr<<"full exact directional panels "<<checks<<" halfspace-pass "<<halfs<<" max N "<<maxN[1]<<","<<maxN[2]<<" kept "<<kept<<" literal "<<out.size()<<"\n";
 for(auto [c,n]:counts)cerr<<c.first<<"#"<<c.second<<":"<<n<<" ";cerr<<"\n";
 cout<<"[";bool f=true;
 for(auto&a:out){
  if(!f)cout<<",";f=false;cout<<"[";
  for(unsigned j=0;j<a.size();j++){if(j)cout<<",";cout<<a[j];}
  cout<<"]";
 }
 cout<<"]\n";
}
