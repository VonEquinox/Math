#define main unused_pair_grid24
#include "t11_pair_grid24.cpp"
#undef main
#include <set>
using S=array<int,7>;
vector<X> sharednodes;S fixx;
N nsets=0,n9=0,n6=0,nco=0,npossible=0;
void visit(B F){
 ++n9;
 bool sub=false,literal=false;
 vector<X> V;
 for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(i!=j){
  auto A=ts[fixx[i]],B0=ts[fixx[j]];
  V.push_back({i,j,~(A.r|B0.r),A.r&~B0.r,B0.r&~A.r,{}});
 }
 bool E[42][42]={};
 auto ix=[&](int i){return (1<<V[i].a)|(1<<V[i].b);};
 for(int i=0;i<42;i++)for(int j=i+1;j<42;j++){
  if(ix(i)&ix(j))continue;
  X a=V[i],b=V[j];a.a=fixx[a.a];a.b=fixx[a.b];b.a=fixx[b.a];b.b=fixx[b.b];
  E[i][j]=cmp(a,b);
 }
 for(int i=0;i<42;i++)for(int j=i+1;j<42;j++)if(E[i][j])for(int k=j+1;k<42;k++)if(E[i][k]&&E[j][k]){
  sub=true;++n6;
  int m=127^ix(i)^ix(j)^ix(k);assert(__builtin_popcount((unsigned)m)==1);
  int l=__builtin_ctz(m);
  array<int,7> U{fixx[V[i].a],fixx[V[j].a],fixx[V[k].a],fixx[l],fixx[V[i].b],fixx[V[j].b],fixx[V[k].b]};
  array<B,7> A;
  for(int i=0;i<7;i++)A[i]=ts[U[i]].r;
  B R0=A[0]&A[1]&A[2]&A[3],R1=A[4]&A[5]&A[6];
  bool ok=true;
  for(int w=0;w<3;w++){
   B r=A[w]&A[4+w];
   if((R0|r)!=A[w]||(R1|r)!=A[4+w])ok=false;
  }
  if(!ok)continue;++nco;literal=true;
  cout<<F;for(int u:U)cout<<" "<<u;cout<<"\n";
 }
 npossible+=literal;
}
void go(int n,int st,array<B,4>C){
 if(n==7){
  ++nsets;B d=C[0]&C[1]&C[2]&C[3];
  if(__builtin_popcount(d)>=9)visit(d);
  return;
 }
 for(int i=st;i<=int(ts.size())-7+n;i++){
  fixx[n]=i;array<B,4>R;for(int j=0;j<4;j++)R[j]=C[j]|ts[i].c[j];
  go(n+1,i+1,R);
 }
}
int main(){
 cin>>ns>>nc;for(int i=0,x,y;i<30;i++)cin>>x>>y;
 for(int i=0;i<ns;i++){T a;cin>>a.m>>a.r;for(B&b:a.c)cin>>b;cin>>a.sh;if(a.sh)ts.push_back(a);}
 assert(ts.size()==62);rawrules();go(0,0,{});
 cerr<<"seven true shared "<<nsets<<" cap9 "<<n9<<" known full 2x3 grids "<<n6<<" consistent partial 2x4 "<<nco<<" supports "<<npossible<<"\n";
}
