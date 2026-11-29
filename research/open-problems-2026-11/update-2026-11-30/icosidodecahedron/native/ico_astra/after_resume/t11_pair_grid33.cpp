#define main unused_pair_grid24
#include "t11_pair_grid24.cpp"
#undef main
using U=uint16_t;
vector<vector<U>> sq;
vector<U> intersect(const vector<U>&a,const vector<U>&b){
 vector<U> z;z.reserve(min(a.size(),b.size()));
 std::set_intersection(a.begin(),a.end(),b.begin(),b.end(),back_inserter(z));return z;
}
long long decent=0,nfull=0,two=0,trip=0;
void finish(int i,int j,int k){
 const X&A=xs[i],&B0=xs[j],&C=xs[k];
 if(count({i,j,k})<3)return;
 ++trip;
 auto x=intersect(sq[A.a*ns+B0.a],sq[A.b*ns+B0.b]);
 if(x.empty())return;
 auto y=intersect(sq[A.a*ns+C.a],sq[A.b*ns+C.b]);
 if(y.empty())return;
 auto z=intersect(sq[B0.a*ns+C.a],sq[B0.b*ns+C.b]);
 if(z.empty())return;
 ++two;
 array<B,4> R{};
 for(int m=0;m<4;m++)R[m]=A.c[m]|B0.c[m]|C.c[m];
 for(auto p:x){
  int a=p/ns,b=p%ns;
  auto it=lower_bound(y.begin(),y.end(),a*ns);
  for(;it!=y.end()&&*it<(a+1)*ns;it++){
   int c=*it%ns;if(!binary_search(z.begin(),z.end(),b*ns+c))continue;
   ++nfull;
   B all=~B(0);
   for(int l=0;l<4;l++)all&=R[l]|ts[a].c[l]|ts[b].c[l]|ts[c].c[l];
   auto sc=__builtin_popcount(all);
   if(sc<10)continue;
   ++counts[sc];
   cout<<all<<" "<<A.a<<" "<<B0.a<<" "<<C.a<<" "<<A.b<<" "<<B0.b<<" "<<C.b<<" "<<a<<" "<<b<<" "<<c<<"\n";
  }
 }
}
int main(){
 cin>>ns>>nc;for(int i=0,x,y;i<30;i++){cin>>x>>y;}
 for(int i=0;i<ns;i++){T a;cin>>a.m>>a.r;for(B&b:a.c)cin>>b;cin>>a.sh;ts.push_back(a);}
 rawrules();assert(ns*ns<65536);
 for(int a=0;a<ns;a++)for(int b=0;b<ns;b++){
  auto A=ts[a],B0=ts[b];X x{a,b,~(A.r|B0.r),A.r&~B0.r,B0.r&~A.r,{}};
  for(int i=0;i<4;i++)x.c[i]=A.c[i]|B0.c[i];
  xs.push_back(x);
 }
 long long e=0;signed maxd=0,n=xs.size();sq.resize(n);
 edgef.resize(n);
 vector<vector<N>> masks(n,vector<N>((n+63)/64));
 for(int i=0;i<n;i++){
  const X&a=xs[i];
  for(int j=i+1;j<n;j++){
   const X&b=xs[j];
   if(!(ts[a.a].sh||ts[a.b].sh||ts[b.a].sh||ts[b.b].sh))continue;
   if(!cmp(a,b))continue;
   edgef[i].push_back(j);masks[i][j>>6]|=N(1)<<(j&63);
   sq[a.a*ns+b.a].push_back(a.b*ns+b.b);
   sq[b.a*ns+a.a].push_back(b.b*ns+a.b);
  }
  e+=edgef[i].size();maxd=max(maxd,int(edgef[i].size()));
 }
 for(auto &a:sq){sort(a.begin(),a.end());a.erase(unique(a.begin(),a.end()),a.end());}
 cerr<<"physical 3x3 graph nodes "<<xs.size()<<" directed edges "<<e<<" maxdegree "<<maxd<<"\n";
 for(int i=0;i<n;i++){
  const X&a=xs[i];
  if(a.a>a.b)continue;
  for(int j:edgef[i])for(int k:edgef[j])if(masks[i][k>>6]>>(k&63)&1)finish(i,j,k);
  if(i%1000==0)cerr<<"check node "<<i<<" prefixes "<<trip<<" all-three-bottom-pairs raw "<<two<<" full square-compatible "<<nfull<<" covers10+ "<<counts[10]<<","<<counts[11]<<"\n";
 }
 cerr<<"3x3 prefixes "<<trip<<" all-three-bottom-pairs  "<<two<<" full square-compatible "<<nfull<<" cover10+:";
 for(int i=10;i<=30;i++)if(counts[i])cerr<<" "<<i<<":"<<counts[i];
 cerr<<"\n";
}
