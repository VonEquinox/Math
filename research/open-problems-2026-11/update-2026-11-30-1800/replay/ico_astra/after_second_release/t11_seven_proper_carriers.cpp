#include <iostream>
#include <cstdint>
#include <algorithm>
#include <map>
#include <vector>
#include <set>
#include <cassert>
#include <array>
using namespace std;
using B=uint32_t;
const B ALL=(1u<<30)-1;
int pop(B q){return __builtin_popcount(q);} int fst(B q){assert(q);return __builtin_ctz(q);}
struct Plane{B p,n,z;};
Plane P[30][30][30];
B R[30],AP[30],AN[30],AL[30];
struct Chart{int m,n,id;array<B,6> F;array<B,8> E;};
vector<Chart> T;
B q0,f0;int j0[7],perm0[7],markedOrder[7];bool planar0;
B physicalE[7];vector<B> physicalF;
map<pair<int,int>,long long>C;
set<array<B,9>> live;
vector<int> bset(B a){vector<int> q;for(;a;a&=a-1)q.push_back(fst(a));return q;}
Plane plane(int a,int b,int c){if(a>b)swap(a,b);if(b>c)swap(b,c);if(a>b)swap(a,b);return P[a][b][c];}
B trim(B h,B f){
 for(B s=h^1;s!=h;){
  s=h;for(B b=ALL^f;b;b&=b-1){int j=fst(b);if(!(h&AP[j]))h&=~AN[j];if(!(h&AN[j]))h&=~AP[j];}
 }
 for(B b=f;b;b&=b-1)if(!(h&AL[fst(b)]))return 0;
 return h;
}
void validate(const Chart&T0){
 ++C[{0,planar0}];array<B,9> K{};
 K[0]=q0;K[1]=f0;K[2]=(T0.m<<3)|T0.n;
 B RR[6]={};
 for(int a=0;a<6;a++){
  B F=T0.F[a],z=~0u,f=0;
  for(int j=0;j<7;j++){if(!(F>>j&1))z&=R[j0[perm0[j]]];else f|=1u<<j0[perm0[j]];}
  RR[a]=trim(z,f0);if(!RR[a])return;
  K[a+3]=f|((F>>7)<<30);
 }
 ++C[{1,planar0}];
 for(int j=0;j<7;j++){
  B b=0;for(int a=0;a<6;a++)if(!(T0.F[a]>>j&1))b|=RR[a];
  if(R[j0[perm0[j]]]&~b)return;
 }
 ++C[{2,planar0}];sort(K.begin()+3,K.end());
 if(live.insert(K).second){
  ++C[{3,planar0}];
  for(B z:K)cout<<z<<" ";cout<<'\n';
 }
}
void place(const Chart&T0,const B*Q,int t,B taken,const int*ord){
 if(t==7){
  for(B r:T0.F){
   r&=127;
   if(pop(r)==2){int a=fst(r),b=fst(r&(r-1));if(!(physicalE[perm0[a]]>>perm0[b]&1))return;}
  }
  validate(T0);return;
 }
 int k=ord[t];
 for(B b=Q[k]&~taken;b;b&=b-1){int j=fst(b);perm0[k]=j;place(T0,Q,t+1,taken|(1u<<j),ord);}
}
void match_faces(const Chart&T0,const vector<int>& f,int l,vector<B>&C0){
 if(l==(int)f.size()){
  B D[7];for(int i=0;i<7;i++){
   D[i]=127;
   for(int j=0;j<l;j++)D[i]&=T0.F[f[j]]>>i&1?C0[j]:127^C0[j];
   if(!D[i])return;
  }
  int o[7]={0,1,2,3,4,5,6};sort(o,o+7,[&](int a,int b){return pop(D[a])<pop(D[b]);});
  place(T0,D,0,0,o);return;
 }
 B s=T0.F[f[l]]&127;int n=pop(s);
 for(B r:physicalF){
  if(pop(r)!=n)continue;bool ok=true;
  for(int k=0;k<l;k++)if(C0[k]==r||pop(r&C0[k])!=pop(s&T0.F[f[k]])){ok=false;break;}
  if(!ok)continue;
  C0.push_back(r);match_faces(T0,f,l+1,C0);C0.pop_back();
 }
}
void cyclic(const Chart&T0,int t,B unused,int last0,int anchor){
 if(t==7){
  if(T0.E[last0]>>anchor&1)validate(T0);
  return;
 }
 for(B b=unused&T0.E[last0];b;b&=b-1){
  int v=fst(b);
  perm0[v]=markedOrder[t];cyclic(T0,t+1,unused^(1u<<v),v,anchor);
 }
}
bool init_hull(){
 auto p=plane(j0[0],j0[1],j0[2]);planar0=(p.z&q0)==q0;
 if(planar0){
  int o=fst(ALL^p.z);vector<int>E[7];
  for(int i=0;i<7;i++)for(int j=0;j<i;j++){
   auto a=plane(j0[i],j0[j],o);if((a.p&q0)&&(a.n&q0))continue;
   E[i].push_back(j);E[j].push_back(i);
  }
  for(auto&e:E)assert(e.size()==2);
  markedOrder[0]=0;markedOrder[1]=E[0][0];for(int i=2;i<7;i++){
   int a=markedOrder[i-1],b=markedOrder[i-2];
   markedOrder[i]=E[a][0]==b?E[a][1]:E[a][0];
  }
  return true;
 }
 set<B>X;
 for(int i=0;i<7;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++){
  auto p=plane(j0[i],j0[j],j0[k]);if((p.p&q0)&&(p.n&q0))continue;
  B f=0;for(int i=0;i<7;i++)if(p.z>>j0[i]&1)f|=1u<<i;
  X.insert(f);
 }
 physicalF.assign(X.begin(),X.end());
 fill(physicalE,physicalE+7,0);
 for(B a:physicalF)for(B b:physicalF){
  B s=a&b;if(pop(s)!=2)continue;
  int i=fst(s),j=fst(s&(s-1));physicalE[i]|=1u<<j;physicalE[j]|=1u<<i;
 }
 return true;
}
int main(){
 for(int i=0;i<30;i++){cin>>R[i]>>AP[i]>>AN[i];AL[i]=AP[i]|AN[i];}
 for(int i=0;i<4060;i++){int a,b,c;B p,n,z;cin>>a>>b>>c>>p>>n>>z;P[a][b][c]={p,n,z};}
 int n;cin>>n;
 for(int i=0;i<n;i++){
  Chart a;cin>>a.m>>a.n;a.id=i;
  for(B&x:a.F)cin>>x;
  fill(a.E.begin(),a.E.end(),0);
  for(int i=0;i<a.n;i++)for(int j=0;j<i;j++){
   B X=(1u<<a.n)-1;for(B r:a.F)if((r>>i&r>>j&1))X&=r;
   if(pop(X)==2){a.E[i]|=1u<<j;a.E[j]|=1u<<i;}
  }
  if(a.n==8){
   B W=a.E[7];for(B t=W;t;t&=t-1)a.E[fst(t)]|=W^(1u<<fst(t));
  }
  T.push_back(a);
 }
 cin>>n;
 for(int i=0;i<n;i++){
  cin>>f0>>q0;
  int t=0;for(B x=q0;x;x&=x-1)j0[t++]=fst(x);
  assert(t==7&&pop(f0)==4&&!(q0&f0));init_hull();++C[{4,planar0}];
  for(const Chart&T0:T){
   if(planar0){for(int v=0;v<7;v++){perm0[v]=markedOrder[0];cyclic(T0,1,127^(1u<<v),v,v);}continue;}
   vector<int> F;for(int j=0;j<6;j++)if(pop(T0.F[j]&127)>=3)F.push_back(j);
   vector<B>C0;match_faces(T0,F,0,C0);
  }
 }
 for(auto&[a,b]:C)cerr<<a.first<<","<<a.second<<":"<<b<<" ";cerr<<"\n";
}
