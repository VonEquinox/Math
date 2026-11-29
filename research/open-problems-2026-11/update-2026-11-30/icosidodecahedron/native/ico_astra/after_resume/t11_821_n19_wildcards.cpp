#define main unused_wildcard24
#include "t11_pair_grid24.cpp"
#undef main
array<int,7> fixx;
vector<int> shared0,priv;
long long nset=0,nraw=0,nlayouts=0,nco0=0,nrank=0;
using A6=array<B,4>;
void run7(B F){
 ++nraw;
 vector<X>V;V.reserve(42);
 for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(i!=j){
  auto a=ts[fixx[i]],b=ts[fixx[j]];
  V.push_back({i,j,~(a.r|b.r),a.r&~b.r,b.r&~a.r,{}});
 }
 bool M[42][42]={};
 auto ix=[&](int t){return (1<<V[t].a)|(1<<V[t].b);};
 for(int i=0;i<42;i++)for(int j=i+1;j<42;j++){
  if(ix(i)&ix(j))continue;
  X a=V[i],b=V[j];a.a=fixx[a.a];a.b=fixx[a.b];b.a=fixx[b.a];b.b=fixx[b.b];
  M[i][j]=cmp(a,b);
 }
 for(int i=0;i<42;i++)for(int j=i+1;j<42;j++)if(M[i][j])for(int z=j+1;z<42;z++)if(M[i][z]&&M[j][z]){
  ++nlayouts;
  int last=__builtin_ctz((unsigned)(127^ix(i)^ix(j)^ix(z)));
  array<int,7>U{fixx[V[i].a],fixx[V[i].b],fixx[V[j].a],fixx[V[j].b],fixx[V[z].a],fixx[V[z].b],fixx[last]};
  B A1=ts[U[0]].r&ts[U[2]].r&ts[U[4]].r&ts[U[6]].r,B1=ts[U[1]].r&ts[U[3]].r&ts[U[5]].r;
  bool ok=true;
  for(int q=0;q<3;q++){
   B a=ts[U[2*q]].r,b=ts[U[2*q+1]].r,r=a&b;
   if((A1|r)!=a||(B1|r)!=b){ok=false;break;}
  }
  if(!ok)continue;
  ++nco0;cout<<F;for(int t:U)cout<<" "<<t;cout<<" -1\n";
 }
}
void run6(B F,const A6&A){
 // A single private shape can add only its one literal eligible column.
 for(int x:priv){
  auto &a=ts[x];B f=~B(0);
  for(int i=0;i<4;i++)f&=A[i]|a.c[i];
  if(__builtin_popcount(f)!=8)continue;
  fixx[6]=x;run7(f);
 }
}
void rec(int k,int st,int n,A6 a){
 if(k==n){
  ++nset;B f=a[0]&a[1]&a[2]&a[3];
  int j=__builtin_popcount(f);
  if(n==6&&j==7){++nrank;run6(f,a);}
  if(n==7&&j==8){++nrank;run7(f);}
  // In the seven-distinct-shared j>=9 case the fully enumerated
  // wildcard theorem proves there is no completed literal 2x3 subgrid.
  return;
 }
 for(int i=st;i<=int(shared0.size())-n+k;i++){
  fixx[k]=shared0[i];A6 b;
  for(int j=0;j<4;j++)b[j]=a[j]|ts[shared0[i]].c[j];
  rec(k+1,i+1,n,b);
 }
}
int main(){
 cin>>ns>>nc;for(int i=0,x,y;i<30;i++)cin>>x>>y;
 for(int i=0;i<ns;i++){T a;cin>>a.m>>a.r;for(B&b:a.c)cin>>b;cin>>a.sh;ts.push_back(a);}
 rawrules();
 for(int i=0,t;i<ns;i++){cin>>t;if(t)(ts[i].sh?shared0:priv).push_back(i);}
 cerr<<"real q16 ordinates used types "<<shared0.size()<<" shared "<<priv.size()<<" one-off\n";
 rec(0,0,6,{});rec(0,0,7,{});
 cerr<<"flags "<<nset<<" true suitable full type seeds "<<nrank<<" legal raw seven "<<nraw<<" literal 2x3 prefix "<<nlayouts<<" full paired shape mask "<<nco0<<"\n";
}
