// Independent, generic bounded nonnegative integer enumeration. Computes actual
// degree-2/4 transforms directly on the ORIGINAL six-dimensional cube. Unlike
// lower_exact.cpp, Y are not represented by edges or with special row formulas;
// at each pivot enumerate the bounded values for all nonzero columns in that
// row. The quartet orientation test is a necessary affine GF(2) relaxation.
#include <algorithm>
#include <array>
#include <climits>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <vector>
using namespace std;using ll=long long;using V=array<int,35>;using P=array<int,21>;
struct C{V q{};P h{};vector<int> nz;};vector<C> Y;vector<vector<P>> Z(35);using B=array<int,7>;vector<int> pairs,triples;
void add(B b){
 int th=count(b.begin(),b.end(),3),nz2=count(b.begin(),b.end(),2),on=count(b.begin(),b.end(),1);
 if(!(th==1&&on==2)&&!(nz2==1&&on==3))return;
 C col;for(int x=1;x<64;x++){int h=0;for(int i=0;i<6;i++)if(x>>i&1)h+=1-b[i];if(h!=1)continue;
  for(int i=0;i<35;i++)col.q[i]+=(__builtin_popcount(x&(127^triples[i]))%2)?1:-1;
  for(int i=0;i<21;i++)col.h[i]+=(__builtin_popcount(x&pairs[i])%2)?1:-1;
 }
 for(int i=0;i<35;i++){assert(col.q[i]%8==0);col.q[i]/=8;if(col.q[i])col.nz.push_back(i);assert(col.q[i]>=0);}
 for(int &t:col.h){assert(t%8==0);t/=8;}
 if(th)Y.push_back(col);else{assert(col.nz.size()==1 && col.q[col.nz[0]]==3);Z[col.nz[0]].push_back(col.h);}
}
void weak(B&b,int i,int rem){if(i==6){b[i]=rem;add(b);return;}for(int x=0;x<=rem;x++){b[i]=x;weak(b,i+1,rem-x);}}
void init(){for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){int p=(1<<i)|(1<<j);pairs.push_back(p);for(int k=j+1;k<7;k++)triples.push_back(p|(1<<k));}B b{};weak(b,0,5);assert(Y.size()==105);for(auto &a:Z)assert(a.size()==4);}
struct Branch{
 int selected[105]={};P goal;ll nodes=0,quad=0,could=0;
 bool exact(const V&d){P res=goal;for(int j=0;j<105;j++)if(selected[j])for(int i=0;i<21;i++)res[i]-=Y[j].h[i]*selected[j];vector<int>ix;for(int l=0;l<35;l++)if(d[l])ix.push_back(l);
 auto f=[&](auto&&self,int at,int j,int count)->bool{if(at==(int)ix.size()){for(int x:res)if(x<0||x%4)return false;return true;}int s=ix[at];if(count<0)count=d[s]/3;if(!count)return self(self,at+1,0,-1);for(int k=j;k<4;k++){for(int i=0;i<21;i++)res[i]-=Z[s][k][i];bool ok=self(self,at,k,count-1);for(int i=0;i<21;i++)res[i]+=Z[s][k][i];if(ok)return true;}return false;};return f(f,0,0,-1);}
 bool gfpass(const V&d){
  P residual=goal;for(int j=0;j<105;j++)if(selected[j])for(int i=0;i<21;i++)residual[i]-=Y[j].h[i]*selected[j];
  int basis[21]={};for(int s=0;s<35;s++){
   assert(d[s]>=0&&d[s]%3==0);int mult=d[s]/3;if(!mult)continue;
   for(int i=0;i<21;i++)residual[i]-=mult*Z[s][0][i];
   for(int v=1;v<4;v++){int b=0;
    for(int i=0;i<21;i++){int del=Z[s][v][i]-Z[s][0][i];assert(!(del%2));if((del/2)&1)b|=1<<i;}
    for(int i=0;i<21;i++)if(b>>i&1){if(!basis[i]){basis[i]=b;break;}b^=basis[i];}
   }
  }
  int test=0;for(int i=0;i<21;i++){if(residual[i]%2)return false;if((residual[i]/2)&1)test|=1<<i;}
  for(int i=0;i<21;i++)if(test>>i&1){if(!basis[i])return false;test^=basis[i];}return true;
 }
 void search(const vector<int>&free,V&d){
  ++nodes; const int n=free.size();vector<int>valid,ub;vector<vector<int>> rows(35);
  for(int j:free){int m=1000;for(int s:Y[j].nz)m=min(m,d[s]/Y[j].q[s]);if(!m)continue;int k=valid.size();valid.push_back(j);ub.push_back(m);for(int s:Y[j].nz)rows[s].push_back(k);}
  if(valid.empty()){for(auto x:d)if(x%3)return;++quad;if(gfpass(d)&&exact(d))++could;return;}
  int pivot=-1;ll best=LLONG_MAX; 
  for(int s=0;s<35;s++){if(rows[s].empty()){if(d[s]%3)return;continue;}
    // Count assignments using bounded row knapsack; ignores coupling via other rows.
    vector<ll> ways(d[s]+1);ways[0]=1;
    for(auto t:rows[s]){auto prev=ways;for(int v=1;v<=ub[t];v++){int qv=Y[valid[t]].q[s]*v;
      for(int h=qv;h<=d[s];h++)ways[h]=min((ll)1000000000,ways[h]+prev[h-qv]);}}
    ll options=0;for(int v=d[s];v>=0;v-=3)options+=ways[v];if(!options)return;
    if(options<=best){best=options;pivot=s;}
  }
  assert(pivot>=0);vector<int> pass,in;
  for(int j:valid)if(Y[j].q[pivot])in.push_back(j);else pass.push_back(j);
  // Enumerate exact value of every candidate variable involving pivot;
  // when finished, its remaining demand is wholly paid by its Z block.
  auto branch=[&](auto&& self,int k)->void{
   if(k==(int)in.size()){if(d[pivot]%3==0)search(pass,d);return;}
   int j=in[k];int maxv=10000;for(int s:Y[j].nz)maxv=min(maxv,d[s]/Y[j].q[s]);
   for(int v=0;v<=maxv;v++){
    selected[j]=v;if(k+1<(int)in.size()||d[pivot]%3==0)self(self,k+1);
    if(v<maxv)for(auto s:Y[j].nz)d[s]-=Y[j].q[s];
   }
   for(auto s:Y[j].nz)d[s]+=Y[j].q[s]*maxv;selected[j]=0;
  };branch(branch,0);
 }
};
int main(int ac,char**av){if(ac!=2)return 2;init();vector<int>vars(105);for(int i=0;i<105;i++)vars[i]=i;
 ifstream f(av[1]);int id,i;ll N=0,n=0,q=0,pass=0;while(f>>id>>i){
  V d{};Branch b;for(auto &v:d)f>>v;for(auto&v:b.goal)f>>v;
  b.search(vars,d);n+=b.nodes;q+=b.quad;pass+=b.could;N++;
  if(b.quad)cout<<"quartic-completions "<<id<<" "<<i<<" "<<b.quad<<" mod2-potential "<<b.could<<'\n';
 }cout<<"INDEPENDENT "<<N<<" nodes "<<n<<" quartic-completions "<<q<<" parity-survivors "<<pass<<'\n';
}
