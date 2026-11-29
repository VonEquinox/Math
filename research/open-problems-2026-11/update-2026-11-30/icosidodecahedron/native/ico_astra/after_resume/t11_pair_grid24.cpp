#include <array>
#include <vector>
#include <iostream>
#include <algorithm>
#include <cstdint>
#include <cassert>
using namespace std;using B=uint32_t;using N=uint64_t;
struct T{B m,r;array<B,4>c;bool sh;};
struct X{int a,b;B z,x,y;array<B,4>c;};
vector<T> ts;vector<X> xs;vector<B> rule(1<<24);vector<vector<int>> edgef;
int ns,nc,dep=0,W=0;bool only=false;
B bit(B v){return v&(-v);}
void rawrules(){
 for(int i=0;i<nc;i++){
  B A,B0;cin>>A>>B0;
  for(int j=0;j<2;j++){
   B pa=4095^A,pb=4095^B0;
   for(B u=pa;;u=(u-1)&pa){
    for(B v=pb;;v=(v-1)&pb){
     rule[((u|A)<<12)|(v|B0)]|=(A<<12)|B0;
     if(!v)break;
    }
    if(!u)break;
   }
   swap(A,B0);
  }
 }
}
bool cmp(const X&a,const X&b){
 if(((a.z|a.y)&b.x)|((a.z|a.x)&b.y)|((a.x|a.y)&b.z))return false;
 B P=ts[a.a].m|ts[b.b].m,Q=ts[a.b].m|ts[b.a].m;
 B need=((P&~Q)<<12)|(Q&~P);
 return (need&rule[(P<<12)|Q])==need;
}
long long pas=0,tri=0;array<N,31> counts{};
int count(const vector<int>&J){ // unique shared types
 int q[8],n=0;
 for(int j:J){q[n++]=xs[j].a;q[n++]=xs[j].b;}
 sort(q,q+n);n=unique(q,q+n)-q;
 int c=0;for(int j=0;j<n;j++)c+=ts[q[j]].sh;
 return c;
}
int score(const X&a,const X&b,const X&c,const X&d){
 B x=~B(0);
 for(int i=0;i<4;i++)x&=a.c[i]|b.c[i]|c.c[i]|d.c[i];
 return __builtin_popcount(x);
}
void output(int a,int b,int c,int d,int x){
 ++counts[x];
 if(x>=9){
  B v=~B(0);
  for(int i=0;i<4;i++)v&=xs[a].c[i]|xs[b].c[i]|xs[c].c[i]|xs[d].c[i];
  cout<<v<<" ";for(int u:{a,b,c,d})cout<<xs[u].a<<" "<<xs[u].b<<" ";cout<<"\n";
 }
}
int main(int argc,char**argv){
 cin>>ns>>nc;for(int i=0,x,y;i<30;i++){cin>>x>>y;}
 for(int i=0;i<ns;i++){T a;cin>>a.m>>a.r;for(B&b:a.c)cin>>b;cin>>a.sh;ts.push_back(a);}
 rawrules();
 for(int a=0;a<ns;a++)for(int b=0;b<ns;b++){
  auto A=ts[a],B0=ts[b];X x{a,b,~(A.r|B0.r),A.r&~B0.r,B0.r&~A.r,{}};
  for(int i=0;i<4;i++)x.c[i]=A.c[i]|B0.c[i];
  xs.push_back(x);
 }
 long long e=0;signed maxd=0;
 edgef.resize(xs.size());
 for(int i=0;i<int(xs.size());i++){
  const X&a=xs[i];
  for(int j=i+1;j<int(xs.size());j++){
   const X&b=xs[j];if(!(ts[a.a].sh+ts[a.b].sh+ts[b.a].sh+ts[b.b].sh>=2))continue;
   if(cmp(a,b))edgef[i].push_back(j);
  }
  e+=edgef[i].size();maxd=max(maxd,int(edgef[i].size()));
 }
 cerr<<"physical 2x4 graph nodes "<<xs.size()<<" directed edges "<<e<<" maxdegree "<<maxd<<"\n";
 if(argc>1)return 0;
 int n=xs.size();vector<vector<N>> masks(n,vector<N>((n+63)/64));
 for(int i=0;i<n;i++)for(auto u:edgef[i])masks[i][u>>6]|=N(1)<<(u&63);
 for(int i=0;i<n;i++){
  const X&a=xs[i];
  if(a.a>a.b)continue;
  for(auto j:edgef[i]){
   const X&b=xs[j];if(count({i,j})<2)continue;
   for(auto k:edgef[j]){
    const X&c=xs[k];if(!(masks[i][k>>6]>>(k&63)&1))continue;
    if(count({i,j,k})<4)continue;
    ++tri;
    auto &A=masks[i],&B0=masks[j];
    for(auto l:edgef[k]){
     if(((A[l>>6]&B0[l>>6])>>(l&63)&1)==0)continue;
     const X&d=xs[l];int s=score(a,b,c,d);
     if(s<9)continue;
     output(i,j,k,l,s);
    }
   }
  }
  if(i%1500==0)cerr<<"check node "<<i<<" ("<<tri<<" triplets; "<<counts[9]<<","<<counts[10]<<","<<counts[11]<<" above 8)\n";
 }
 cerr<<"triplets "<<tri<<" all actual positive additive target upper layouts";for(int i=9;i<=30;i++)if(counts[i])cerr<<" "<<i<<":"<<counts[i];
 cerr<<"\n";
return 0;
}
