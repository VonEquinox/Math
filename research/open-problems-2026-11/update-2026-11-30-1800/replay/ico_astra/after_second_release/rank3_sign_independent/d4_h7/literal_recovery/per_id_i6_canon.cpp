#include<bits/stdc++.h>
using namespace std;
using Mask=uint16_t;using W=vector<Mask>;using C=array<int,11>;using P=array<int,4>;
static const unsigned ALL=(1u<<11)-1;
int pc(unsigned a){return __builtin_popcount(a);}
C refine(const W&W0,C c){
 for(int rounds=0;rounds<11;++rounds){
  array<vector<uint64_t>,11> h;
  for(int f:W0){
   uint64_t a=0;array<int,11> u{};int n=0;
   for(unsigned g=f;g;g&=g-1)u[n++]=c[__builtin_ctz(g)]+1;
   sort(u.begin(),u.begin()+n);
   for(int j=0;j<n;++j)a=(a<<4)|u[j];
   for(unsigned g=f;g;g&=g-1)h[__builtin_ctz(g)].push_back(a);
  }
  array<int,11> p,o;
  for(int i=0;i<11;++i){sort(h[i].begin(),h[i].end());p[i]=i;}
  sort(p.begin(),p.end(),[&](int a,int b){return c[a]<c[b]||(c[a]==c[b]&&h[a]<h[b]);});
  int k=-1,pr=-1;
  for(int i:p){if(pr<0||c[pr]!=c[i]||h[pr]!=h[i])++k;o[i]=k;pr=i;}
  if(o==c)return o;
  c=o;
 }
 return c;
}
const vector<P> G{{0,1,2,3},{1,0,3,2}}; const P M{4,5,9,10}; const array<int,7> N{0,1,2,3,6,7,8};
W canon(const W&W0){
 C c{0,0,0,0,2,2,1,1,1,3,3};c=refine(W0,c);
 P q{11,11,11,11};vector<P>J;
 for(auto&p:G){
  P t;for(int i=0;i<4;++i)t[i]=c[M[p[i]]];if(t<q){q=t;J.clear();}if(t==q)J.push_back(p);
 }
 W ans;
 for(auto&m:J){
  C d=c;for(int i=0;i<4;++i)d[M[m[i]]]=11+i;d=refine(W0,d);
  array<int,7> p=N;
  sort(p.begin(),p.end(),[&](int a,int b){return pair(d[a],a)<pair(d[b],b);});
  vector<pair<int,int>> eq;
  for(int a=0,b=0;a<7;a=b){b=a+1;while(b<7&&d[p[a]]==d[p[b]])++b;if(b-a>1)eq.push_back({a,b});}
  auto dfs=[&](auto&&self,int j)->void{
   if(j<(int)eq.size()){
    auto[a,b]=eq[j];do self(self,j+1);while(next_permutation(p.begin()+a,p.begin()+b));return;
   }
   array<int,11>A;for(int i=0;i<7;++i)A[p[i]]=1<<N[i];for(int i=0;i<4;++i)A[M[m[i]]]=1<<M[i];
   W W1;W1.reserve(W0.size());for(unsigned v:W0){
    int w=0;for(unsigned b=v;b;b&=b-1)w|=A[__builtin_ctz(b)];W1.push_back(w);
   }
   sort(W1.begin(),W1.end());if(ans.empty()||W1<ans)ans=move(W1);
  };dfs(dfs,0);
 }
 return ans;
}
struct Hasher{
 size_t operator()(W const&w)const noexcept{uint64_t v=0xcbf29ce484222325ULL;for(unsigned z:w){v=(v^z)*0x100000001b3ULL;}return v;}
};
int main(int argc,char**argv){
 assert(argc==3);ifstream f(argv[1]);ofstream o(argv[2]);assert(f&&o);
 int n,k=0;unordered_set<W,Hasher>X;
 while(f>>n){assert(n>=30);W w(n);for(auto&h:w){int a;f>>a;h=a;}
  auto v=canon(w);X.insert(v);o<<v.size();for(int j:v)o<<" "<<j;o<<"\n";++k;
 }
 cout<<"PASS exact per-ID marker-labelled relabels "<<k<<" → "<<X.size()<<endl;
}

