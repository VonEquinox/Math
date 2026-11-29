#define main unused_pair_grid24
#include "t11_pair_grid24.cpp"
#undef main
using U=uint16_t;
vector<vector<U>> sq;
vector<U> intersect(const vector<U>&a,const vector<U>&b){
 vector<U> z;z.reserve(min(a.size(),b.size()));
 set_intersection(a.begin(),a.end(),b.begin(),b.end(),back_inserter(z));return z;
}
vector<B> L[2]; B D; int h;
long long nfull=0,npre=0;
bool adm(B r,int s){ for(B t:L[s])if((r&t)==t)return true; return false;}
void finish(int i,int j,int k){
 const X&A=xs[i],&B0=xs[j],&C=xs[k];
 B p0=ts[A.a].r&ts[B0.a].r&ts[C.a].r,p1=ts[A.b].r&ts[B0.b].r&ts[C.b].r;
 if(!adm(p0,1)||!adm(p1,1))return;++npre;
 auto x=intersect(sq[A.a*ns+B0.a],sq[A.b*ns+B0.b]);if(x.empty())return;
 auto y=intersect(sq[A.a*ns+C.a],sq[A.b*ns+C.b]);if(y.empty())return;
 auto z=intersect(sq[B0.a*ns+C.a],sq[B0.b*ns+C.b]);if(z.empty())return;
 array<B,4> U0{};
 B f0=ts[A.a].r&ts[A.b].r,f1=ts[B0.a].r&ts[B0.b].r,f2=ts[C.a].r&ts[C.b].r;
 for(int m=0;m<4;m++)U0[m]=A.c[m]|B0.c[m]|C.c[m];
 for(auto p:x){
  int a=p/ns,b=p%ns;
  if(!adm(f0&ts[a].r,0)||!adm(f1&ts[b].r,0))continue;
  auto it=lower_bound(y.begin(),y.end(),a*ns);
  for(;it!=y.end()&&*it<(a+1)*ns;it++){
   int c=*it%ns;
   if(!binary_search(z.begin(),z.end(),b*ns+c))continue;
   if(!adm(f2&ts[c].r,0)||!adm(ts[a].r&ts[b].r&ts[c].r,1))continue;
   ++nfull;
   B all=~D;
   for(int l=0;l<4;l++)all&=U0[l]|ts[a].c[l]|ts[b].c[l]|ts[c].c[l];
   auto sc=__builtin_popcount(all);if(sc<h)continue;++counts[sc];
   cout<<D<<" "<<all<<" "<<A.a<<" "<<B0.a<<" "<<C.a<<" "<<A.b<<" "<<B0.b<<" "<<C.b<<" "<<a<<" "<<b<<" "<<c<<"\n";
  }
 }
}
int main(){
 cin>>ns>>nc;for(int i=0,x,y;i<30;i++)cin>>x>>y;
 for(int i=0;i<ns;i++){T a;cin>>a.m>>a.r;for(B&b:a.c)cin>>b;cin>>a.sh;ts.push_back(a);}
 rawrules();
 int q;cin>>q;
 for(int t=0;t<q;t++){
  cin>>D>>h;for(int j=0;j<2;j++){int n;cin>>n;L[j].resize(n);for(B &x:L[j])cin>>x;}
  xs.clear();counts={};nfull=npre=0;
  sq.clear();sq.resize(ns*ns);
  for(int a=0;a<ns;a++)for(int b=0;b<ns;b++){
   auto A=ts[a],B0=ts[b];
   if(!adm(A.r,1)||!adm(B0.r,1)||!adm(A.r&B0.r,0))continue;
   X x{a,b,~(A.r|B0.r),A.r&~B0.r,B0.r&~A.r,{}};
   for(int i=0;i<4;i++)x.c[i]=A.c[i]|B0.c[i];
   xs.push_back(x);
  }
  long long e=0;int n=xs.size();edgef.assign(n,{});
  vector<vector<N>> masks(n,vector<N>((n+63)/64));
  for(int i=0;i<n;i++){
   const X&a=xs[i];
   for(int j=i;j<n;j++){
    const X&b=xs[j];
    if(!cmp(a,b)||!adm(ts[a.a].r&ts[b.a].r,1)||!adm(ts[a.b].r&ts[b.b].r,1))continue;
    edgef[i].push_back(j);masks[i][j>>6]|=N(1)<<(j&63);
    sq[a.a*ns+b.a].push_back(a.b*ns+b.b);
    sq[b.a*ns+a.a].push_back(b.b*ns+a.b);
   }
   e+=edgef[i].size();
  }
  for(auto &a:sq){sort(a.begin(),a.end());a.erase(unique(a.begin(),a.end()),a.end());}
  for(int i=0;i<n;i++){
   if(xs[i].a>xs[i].b)continue;
   for(int j:edgef[i])for(int k:edgef[j])if(masks[i][k>>6]>>(k&63)&1)finish(i,j,k);
  }
  cerr<<"gamma "<<D<<" n="<<n<<" e="<<e<<" pre="<<npre<<" all="<<nfull<<" target:";
  for(int i=h;i<=30;i++)if(counts[i])cerr<<" "<<i<<":"<<counts[i];
  cerr<<"\n";
 }
}
