/* Generate row/column permutation orbits of terminal observation shapes. C++17.
   Args: p q degree_cap maximum_edges. */
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <map>
#include <unordered_set>
#include <vector>
#include <string>
using namespace std;
int P,Q,R,B,T,full,M;
vector<int> d; unsigned long long visited=0,leaves=0;
vector<int> masks[16],rows;
vector<unsigned long long> pairs; unsigned long long pairfull=0;
set<vector<int>> shapes;
inline int bc(unsigned z){return __builtin_popcount(z);}
inline int pc(unsigned long long z){return __builtin_popcountll(z);}
long long parities=0;
bool possibleParity(const vector<int>& cs){
  int parent[200],lp[200]={};for(int k=0;k<P*Q;++k)parent[k]=k;
  auto walk=[&](int a){int v=0;while(parent[a]!=a){v^=lp[a];a=parent[a];}return pair<int,int>(a,v);};
  auto neq=[&](int a,int b){auto [x,u]=walk(a);auto[y,v]=walk(b);if(x==y)return (u^v)==1;parent[x]=y;lp[x]=1^u^v;return true;};
  for(int i=0;i<P;i++)for(int k=0;k<i;k++){int m=rows[i]&rows[k];if(m&&!(m&(m-1))){int j=__builtin_ctz(m);if(!neq(i*Q+j,k*Q+j))return false;}}
  for(int j=0;j<Q;j++)for(int l=0;l<j;l++){int m=cs[j]&cs[l];if(m&&!(m&(m-1))){int i=__builtin_ctz(m);if(!neq(i*Q+j,i*Q+l))return false;}}
  return true;
}
vector<int> canonical(const vector<int>& cs){
   vector<pair<vector<int>,int>> keys;
   for(int i=0;i<P;i++){
     vector<int> key={-d[i]};
     vector<int> near;for(int j=0;j<Q;j++)if(cs[j]>>i&1)near.push_back(bc(cs[j]));sort(near.begin(),near.end());
     key.insert(key.end(),near.begin(),near.end());
     vector<int> ints;for(int k=0;k<P;k++)if(k!=i)ints.push_back(32*d[k]+bc(rows[k]&rows[i]));sort(ints.begin(),ints.end());key.insert(key.end(),ints.begin(),ints.end());keys.push_back({key,i});
   }
   sort(keys.begin(),keys.end());
   vector<vector<int>> groups;for(int i=0;i<P;i++){
      if(i==0||keys[i].first!=keys[i-1].first)groups.push_back({});
      groups.back().push_back(keys[i].second);
   }
   vector<int> perm,best;perm.reserve(P);
   auto rec=[&](auto&&f,int g)->void{
     if(g==(int)groups.size()){
       vector<int>x; x.reserve(Q);for(int t:cs){int a=0;for(int i=0;i<P;i++)if(t>>perm[i]&1)a|=1<<i;x.push_back(a);}sort(x.begin(),x.end());if(best.empty()||x<best)best=x;return;
     }
     auto a=groups[g];do{int n=perm.size();perm.insert(perm.end(),a.begin(),a.end());f(f,g+1);perm.resize(n);}while(next_permutation(a.begin(),a.end()));
   };rec(rec,0);return best;
}
// All constraints between finished rows are already final. The XOR graph they
// induce in each column must be bipartite, although column-pair constraints are
// not yet known and are not used. This prefix test rejects triangles ending at
// the most recently appended row. The complete test rejects any odd cycle.
bool prefixOK(int h){
  if(h<3)return true;int R=rows[h-1];
  for(int i=0;i<h-1;i++){int a=R&rows[i];if(!a||(a&(a-1)))continue;
    for(int j=i+1;j<h-1;j++)if((R&rows[j])==a && (rows[i]&rows[j])==a)return false;}
  return true;
}
bool canonicalSwap(int h){
 if(h<3 || h>8)return true;
 int last=h-1;
 for(int i=last-1;i>=0&&d[i]==d[last];--i){
  if(rows[i]==rows[last])continue;
  int cnt[256]={};
  for(int j=0;j<Q;j++){int word=0;for(int k=0;k<h;k++){int rr=k==i?last:k==last?i:k;word=2*word+int((rows[rr]>>j)&1);}++cnt[word];}
  bool finished=false;
  for(int k=0;k<h&&!finished;k++){int j=0;
   for(int x=(1<<h)-1;x>=0&&!finished;--x)if(cnt[x]){
    int bv=(x>>(h-1-k))&1;
    for(int c=0;c<cnt[x];++c,++j)if(bv!=((rows[k]>>j)&1)){if(bv)return false;finished=true;break;}
   }
  }
 }
 return true;
}
void run(int h,vector<int>&cols,unsigned long long cp){
   if(!prefixOK(h))return;
   if(h>=3 && h<=6 && !canonicalSwap(h))return;
   if(h>=2 && h<P){for(int j=0;j<Q;j++){
     int uncovered=0;for(int k=0;k<Q;k++)if(k!=j && !(cols[j]&cols[k]))++uncovered;
     int n=min(R-bc(cols[j]),P-h),can=0;for(int i=0;i<n;i++)can+=d[h+i]-1;
     if(uncovered>can)return;}}
   visited++;
   if(h==P){
       if(cp!=pairfull)return;
       for(int x:cols)if(bc(x)<2||bc(x)>R)return;
       leaves++;
       if(!possibleParity(cols))return;parities++;
       shapes.insert(canonical(cols));return;
   }
   int miss=pc(pairfull^cp),up=0;
   for(int a=h;a<P;++a)up+=d[a]*(d[a]-1)/2;
   if(up<miss)return;
   int dnow=d[h];
   for(int mask:masks[dnow]){
       // Fix a double-lex representative: among row permutations inside each
       // degree group and ALL column permutations take a row-major lex maximum
       // (column 0 most significant). Rows of equal degree and entire columns
       // must both be nonincreasing lex; later prefix refinements preserve this.
       if(h && d[h-1]==d[h] && rows[h-1]!=mask){int dif=rows[h-1]^mask;
          if(!(rows[h-1]&(dif&-dif)))continue;}
       if(pc(pairs[mask]&~cp)+up-dnow*(dnow-1)/2<miss)continue;
       bool good=true;
       for(int k=0;k<h;k++)if(!(rows[k]&mask)){good=false;break;}
       if(!good)continue;
       for(int j=0;j<Q;j++){
          if(j && cols[j]==cols[j-1] && (mask>>j&1) && !(mask>>(j-1)&1)) {good=false;break;}
          int v=bc(cols[j])+int((mask>>j)&1);
          if(v>R || v+(P-1-h)<2){good=false;break;}
       }
       if(!good)continue;
       rows[h]=mask;
       for(int j=0;j<Q;j++)if((mask>>j)&1)cols[j]|=1<<h;
       run(h+1,cols,cp|pairs[mask]);
       for(int j=0;j<Q;j++)if((mask>>j)&1)cols[j]^=1<<h;
   }
}
void deg(int h,int maxd,int sum,int paircount){
   if(h==P){
       if(paircount<Q*(Q-1)/2||sum<2*Q)return;
       vector<int>cols(Q,0);run(0,cols,0);return;
   }
   for(int z=2;z<=maxd;z++){
      if(sum+z+2*(P-h-1)>B)continue;
      d[h]=z;deg(h+1,z,sum+z,paircount+z*(z-1)/2);
   }
}
int main(int argc,char **argv){
  if(argc!=5)return 2;
  P=atoi(argv[1]);Q=atoi(argv[2]);R=atoi(argv[3]);B=atoi(argv[4]);
  if(Q*(Q-1)/2>63)return 2;
  d.resize(P);rows.resize(P);full=(1<<Q)-1;pairs.resize(1<<Q);
  for(int m=1;m<=full;++m){
    int k=0;unsigned long long s=0;for(int i=0;i<Q;i++)for(int j=0;j<i;j++,k++)if((m>>i&1)&&(m>>j&1))s|=1ULL<<k;
    pairs[m]=s; masks[bc(m)].push_back(m);
  }pairfull=pairs[full];deg(0,min(Q,R),0,0);
  cerr<<P<<" "<<Q<<" visits "<<visited<<" leaves "<<leaves<<" paritysurvivorleaves "<<parities<<" parityorbits "<<shapes.size()<<"\n";
  for(const auto& c:shapes){for(int x:c)cout<<x<<" ";cout<<"\n";}
}
