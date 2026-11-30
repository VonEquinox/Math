/* Independently count positive circuits using quotient lifts, not 3D cofactor
 * signs for minimality. Height parameters are every exact fan face; for m=2
 * use the verified t=-1 wall, for m=3 fixed quotient's order with two heights.
 */
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using H=array<int64_t,3>;
using W=uint64_t;
int pc(int x){return __builtin_popcount((unsigned)x);}
int fst(int x){return __builtin_ctz((unsigned)x);}
int sign(int64_t x){return (x>0)-(x<0);}
H cross(H a,H b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
int64_t dot(H a,H b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
H norm(H a,bool undirected){
 int64_t g=gcd(gcd(a[0],a[1]),a[2]);
 if(!g)return{0,0,0};
 if(undirected&&(a[0]?a[0]:a[1]?a[1]:a[2])<0)g=-g;
 for(auto&x:a)x/=g;return a;
}
H neg(H a){for(auto&x:a)x=-x;return a;}
H add(H a,H b){for(int k=0;k<3;k++)a[k]+=b[k];return a;}
int m,L,Q,ax,al[8],seq[8],ori[8],f0,f1,f2=-1;
array<H,8> q{};
int A1=0,A2=0,ZE=0,RACK=0;
vector<pair<int,vector<pair<int,int>>>> cir;
vector<pair<int,int>> joint;
set<vector<int>> role;
map<pair<int,int>,long long> hist;
long long real=0,pret=0,half=0,ge=0;
bool zer(H x){return !x[0]&&!x[1]&&!x[2];}
uint64_t bit(int i){return (uint64_t)1<<i;}
int64_t det2(H a,H b){return a[0]*b[1]-a[1]*b[0];}
int ide(int i,int j){return (int)det2(q[i],q[j])*ori[i]*ori[j];}
void pcir(){
 cir.clear();joint.clear();
 for(int i=0;i<Q;i++)for(int j=i+1;j<Q;j++){
  if(al[i]==al[j]&&ori[i]!=ori[j])
   cir.push_back({(1<<i)|(1<<j),{{i,1},{j,1}}});
  for(int k=j+1;k<Q;k++){
   int a=ide(j,k),b=ide(k,i),c=ide(i,j);
   if(a&&sign(a)==sign(b)&&sign(b)==sign(c))
    cir.push_back({(1<<i)|(1<<j)|(1<<k),{{i,abs(a)},{j,abs(b)},{k,abs(c)}}});
  }
 }
 for(int I=0;I<(1<<Q);I++)if(pc(I)==3||pc(I)==4){
  int r=1;for(int x=I;x;x&=x-1)if(al[fst(x)]!=al[fst(I)])r=2;
  if(pc(I)!=r+2)continue;
  int a=-1,b=-1,k=0;
  for(int j=0;j<(int)cir.size();j++)if((I&cir[j].first)==cir[j].first){
   if(!k)a=j;if(k==1)b=j;k++;
  }
  if(k==2&&(cir[a].first|cir[b].first)==I)joint.emplace_back(a,b);
 }
}
void crunch(H h,const int* jaxis,int zg,int mask0,int mask1) {
 array<H,10> source{};
 for(int i=0;i<m;i++)source[i]={0,0,i<ax?1:-1};
 for(int i=0;i<Q;i++)source[m+i]={ori[i]*q[i][0],ori[i]*q[i][1],jaxis[i]<0?0:ori[i]*h[jaxis[i]]};
 int plus=0,minus=0;for(H x:source){plus+=x[2]>0;minus+=x[2]<0;}
 if(min(plus,minus)<2)return;
 pret++;
 int ntr=0;
 for(int i=0;i<10;i++){
  int nr=0;bool first=true;
  for(int j=0;j<10;j++)if(zer(cross(source[i],source[j]))){nr++;first&=j>=i;}
  if(nr>3)return;
  if(nr==3&&first)if(++ntr>1)return;
  for(int j=i+1;j<10;j++){
   H x=cross(source[i],source[j]);if(zer(x))continue;
   int p=0,n=0;for(H b:source){auto a=dot(x,b);p+=a>0;n+=a<0;}
   if(p+n<5||min(p,n)<2)return;
  }
 }
 half++;
 vector<int> L0,height;
 for(int i=0;i<ax;i++)for(int j=ax;j<m;j++)L0.push_back((1<<i)|(1<<j));
 for(auto &c:cir){
  int64_t ht=0;for(auto[i,v]:c.second)ht+=v*source[m+i][2];
  int s=sign(ht);height.push_back(s);int bd=c.first<<m;
  if(!s)L0.push_back(bd);
  else if(s<0)for(int i=0;i<ax;i++)L0.push_back(bd|(1<<i));
  else for(int i=ax;i<m;i++)L0.push_back(bd|(1<<i));
 }
 for(auto[a,b]:joint)if(height[a]*height[b]==-1)L0.push_back((cir[a].first|cir[b].first)<<m);
 int box=(1<<m)-1,first=(mask0<<m)|box,sec=(mask1<<m)|box,trans=zg<<m;
 int sh[3]={};for(int t:L0){sh[0]+=(t&first)==t;sh[1]+=(t&sec)==t;sh[2]+=(t&trans)==t;}
 if(min(sh[0],sh[1])<3||sh[2]<2)return;
 real++;
 const int N=L0.size();
 if(N<19)return;
 sort(L0.begin(),L0.end());assert(adjacent_find(L0.begin(),L0.end())==L0.end());
 for(int i=-1;i<L;i++){
  if(i==f0||i==f1)continue;
  int t=box;for(int j=0;j<Q;j++)if(al[j]==i)t|=1<<(j+m);
  int k=0,ab=0,full=0,ST=0;
  for(int y:L0){
   bool a=(y&first)==y,b=(y&sec)==y,c=(y&t)==y,d=(y&trans)==y;
   k+=c;ab+=a||b;full+=a||b||c||d;ST+=c||d;
  }
  if(k==0||full<7)continue;
  for(int d=1;d<=2;d++){
   if(k<d||min(5,sh[0]+1)+min(5,sh[1]+1)<9-d)continue;
   if(ab+1<=5||(d==1&&ab+1<=6))continue;
   if((d==1&&ST<=2)||(d==2&&ST<=3))continue;
   hist[{d,N}]++;++ge;
   vector<int> V{d,N,first,sec,t,trans};
   V.insert(V.end(),L0.begin(),L0.end());role.emplace(move(V));
  }
 }
}
struct Ray{H v;W p,n;};
vector<H> faces(int zg,const int* jaxis){
 int d=Q-5;
 set<H> A0;
 for(int i=0;i<d;i++){H h{};h[i]=1;A0.insert(h);}
 for(int i=0;i<Q;i++)for(int j=i+1;j<Q;j++)for(int k=j+1;k<Q;k++){
  H v{};if(jaxis[i]>=0)v[jaxis[i]]=det2(q[j],q[k]);if(jaxis[j]>=0)v[jaxis[j]]=det2(q[k],q[i]);if(jaxis[k]>=0)v[jaxis[k]]=det2(q[i],q[j]);
  if(!zer(v))A0.insert(norm(v,true));
 }
 vector<H>A(A0.begin(),A0.end());
 assert(A.size()<32);
 set<H> rp;
 if(d==2){for(H a:A0){auto z=norm({a[1],-a[0],0},true);rp.insert(z);rp.insert(neg(z));}}
 else for(size_t i=0;i<A.size();i++)for(size_t j=i+1;j<A.size();j++){
  H z=norm(cross(A[i],A[j]),true);if(!zer(z)){rp.insert(z);rp.insert(neg(z));}
 }
 vector<Ray> R;
 for(H a:rp){
  W positive=0,negative=0;
  for(size_t i=0;i<A.size();i++){const auto x=dot(a,A[i]);if(x>0)positive|=bit(i);if(x<0)negative|=bit(i);}
  R.push_back({a,positive,negative});
 }
 map<pair<W,W>,H> patterns;
 auto addpt=[&](W p,W n,H v){
  for(int k=0;k<d;k++)if(!v[k])return;
  patterns.emplace(make_pair(p,n),v);
 };
 for(size_t i=0;i<R.size();i++){
  auto a=R[i];addpt(a.p,a.n,a.v);
  for(size_t j=i+1;j<R.size();j++){
   auto b=R[j];W p=a.p|b.p,n=a.n|b.n;
   if(p&n)continue;
   H c=add(a.v,b.v);addpt(p,n,c);
   if(d==2)continue;
   for(size_t k=j+1;k<R.size();k++){
    auto q=R[k];W pp=q.p|p,nn=q.n|n;
    if(!(pp&nn))addpt(pp,nn,add(c,q.v));
   }
  }
 }
 vector<H> out;for(auto&[p,v]:patterns)out.push_back(v);return out;
}
struct Sector{int z,J[8];vector<H> V;};
vector<Sector> Z;
void orientation(int a,int i){
 if(a<L){
  bool d=a==f0||a==f1;
  for(int k=d;k<=seq[a]-d;k++){
   for(int p=0;p<seq[a];p++)ori[i+p]=p<k?1:-1;
   orientation(a+1,i+seq[a]);
  }
  return;
 }
 pcir();
 int qA=0,qB=0;
 for(int j=0;j<Q;j++){if(al[j]==f0)qA|=1<<j;if(al[j]==f1)qB|=1<<j;}
 for(auto& S:Z){
  int t=0;for(auto& x:cir)t+=(x.first&S.z)==x.first;
  if(t<2)continue;
  for(auto h:S.V)for(ax=0;ax<=m;ax++)crunch(h,S.J,S.z,qA,qB);
 }
}
void setq(array<H,8> q0){
 Z.clear();
 for(int z=0;z<(1<<Q);z++)if(pc(z)==5){
  Sector S;S.z=z;int t=0;
  for(int i=0;i<Q;i++){S.J[i]=(z>>i&1)?-1:t++;q[i]=q0[al[i]];}
  S.V=faces(z,S.J);
  Z.push_back(move(S));
 }
 orientation(0,0);
}
void comp(int r,vector<int>&a){
 if(!r){
  f0=0;L=2+a.size();
  for(f1=1;f1<L;f1++){
   int p=0,j=0;
   for(int i=0;i<L;i++){
    seq[i]=(i==f0||i==f1)?5-m:a[p++];
    for(int g=0;g<seq[i];g++)al[j++]=i;
   }
   assert(j==Q);
   if(m==3){
    array<H,8>x{};for(int i=0;i<L;i++)x[i]={1,2*i,0};setq(x);
   }else{
    assert(L<=4);
    array<H,8>x{{{1,0,0},{1,1,0},{0,1,0},{1,-2,0}}};
    if(L==3)setq(x);
    else{
     setq(x);x[3]={1,-1,0};setq(x);x[3]={2,-1,0};setq(x);
    }
   }
  }
  return;
 }
 for(int k=1;k<=min(r,5-m);k++){a.push_back(k);comp(r-k,a);a.pop_back();}
}
int main(int argc,char** argv){
 assert(argc==2);m=atoi(argv[1]);assert(m==2||m==3);Q=10-m;
 vector<int>a;comp(Q-2*(5-m),a);
 cerr<<"true height realizations "<<pret<<" all plane/axis bounds "<<half<<" dense short footprints "<<real<<" transmitted "<<ge<<" exact literal roles "<<role.size()<<"\n";
 for(auto[x,n]:hist)cerr<<x.first<<"#"<<x.second<<":"<<n<<" ";cerr<<"\n";
 cout<<"[";bool fi=true;
 for(auto&a:role){if(!fi)cout<<",";fi=false;cout<<"[";for(size_t i=0;i<a.size();i++){if(i)cout<<",";cout<<a[i];}cout<<"]";}
 cout<<"]\n";
}
