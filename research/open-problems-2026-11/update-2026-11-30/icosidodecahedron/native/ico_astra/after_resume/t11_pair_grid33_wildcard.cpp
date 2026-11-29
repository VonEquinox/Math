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
 const X*A[3]={&xs[i],&xs[j],&xs[k]};
 if(count({i,j,k})<5)return;
 ++trip;
 array<B,4> Rs{};for(int m=0;m<4;m++)Rs[m]=A[0]->c[m]|A[1]->c[m]|A[2]->c[m];
 for(int miss=0;miss<3;miss++){
  int t=(miss+1)%3,u=(miss+2)%3;
  auto x=intersect(sq[A[t]->a*ns+A[u]->a],sq[A[t]->b*ns+A[u]->b]);
  if(x.empty())continue;
  ++two;
  for(auto p:x){
   int a=p/ns,b=p%ns;
   B all=~B(0);for(int l=0;l<4;l++)all&=Rs[l]|ts[a].c[l]|ts[b].c[l];
   auto sc=__builtin_popcount(all);if(sc<10)continue;
   ++nfull;
   int Z[3][3];
   for(int q=0;q<3;q++){Z[0][q]=A[q]->a;Z[1][q]=A[q]->b;Z[2][q]=-1;}
   Z[2][t]=a;Z[2][u]=b;
   B R[3]={~0u,~0u,~0u},C[3]={~0u,~0u,~0u};
   for(int r=0;r<3;r++)for(int c=0;c<3;c++)if(Z[r][c]>=0){B s=ts[Z[r][c]].r;R[r]&=s;C[c]&=s;}
   bool ok=true;
   for(int r=0;r<3;r++)for(int c=0;c<3;c++)if(Z[r][c]>=0){
    B s=ts[Z[r][c]].r;if(((R[r]|C[c])&s)!=s)ok=false;
   }
   if(!ok)continue;
   ++counts[sc];
   cout<<all;for(auto &d:Z)for(int x:d)cout<<" "<<x;cout<<"\\n";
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
   if(ts[a.a].sh+ts[a.b].sh+ts[b.a].sh+ts[b.b].sh<3)continue;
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
  if(i%1000==0)cerr<<"check node "<<i<<" prefixes "<<trip<<" two-known-bottom-cells raw "<<two<<" full square-compatible "<<nfull<<" covers10+ "<<counts[10]<<","<<counts[11]<<"\n";
 }
 cerr<<"3x3 prefixes "<<trip<<" two-known-bottom-cells  "<<two<<" full square-compatible "<<nfull<<" cover10+:";
 for(int i=10;i<=30;i++)if(counts[i])cerr<<" "<<i<<":"<<counts[i];
 cerr<<"\n";
}
