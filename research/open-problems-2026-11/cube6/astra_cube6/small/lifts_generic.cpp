// Includes all real six-cube traces; a chosen restricted plane need not be maximal.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using P=array<int,7>;using V=array<int,63>;
int K,M,delta;vector<U>cols;unordered_map<U,int>edgeID;unordered_map<U,P>canon;unordered_map<U,int>den;
U cv(const P&a,int d){U m=0;for(int x=1;x<64;x++){int z=0;for(int j=0;j<6;j++)if(x>>j&1)z+=a[j];if(z==d)m|=1ull<<(x-1);}return m;}
U full=(1ull<<63)-1,cut=(~0ull >> 32)<<31;
struct W{vector<U>layers;int eval(U v)const{int s=0;for(U b:layers)s+=__builtin_popcountll(v&b);return s;}};vector<W>Wfix;
void weights(){for(auto a:{array<int,3>{10,2,1},array<int,3>{1,1,1},array<int,3>{5,1,3},array<int,3>{0,1,1},array<int,3>{1,0,0},array<int,3>{2,0,1},array<int,3>{1,1,0},array<int,3>{0,1,0},array<int,3>{0,0,1}}){W z;for(int layer=1;layer<=*max_element(a.begin(),a.end());layer++){U v=0;for(int j=1;j<=63;j++){int rk=__builtin_popcount(j);if(a[min(rk,7-rk)-1]>=layer)v|=1ull<<(j-1);}z.layers.push_back(v);}Wfix.push_back(z);}}
unordered_map<U,int> defc;vector<U> witness;
struct Test{long long nodes=0;bool yes=false;
 void dfs(vector<vector<U>>g,vector<int>idx,V r,int room,unsigned edgemask){
  ++nodes;const int n=g.size();
  if(n==0){if(*max_element(r.begin(),r.end())<=0)yes=true;return;}
  vector<pair<int,int>> singleton;
  for(int it=0;;it++){
   bool change=false;array<int,63>possible{};vector<U>support(n),all(n);U live=0;
   for(int i=0;i<63;i++)if(r[i]>0)live|=1ull<<i;
   for(int j=0;j<n;j++){
    int old=g[j].size();g[j].erase(remove_if(g[j].begin(),g[j].end(),[&](U a){auto it=edgeID.find(a);return it!=edgeID.end()&&(edgemask>>it->second&1);}),g[j].end());if(g[j].empty())return;change|=old!=(int)g[j].size();
    U a=0,u=full;for(U z:g[j])a|=z,u&=z;all[j]=u;support[j]=a;for(U v=a&live;v;v&=v-1)possible[__builtin_ctzll(v)]++;
   }
   U req=0;for(int i=0;i<63;i++){if(r[i]>possible[i])return;if(r[i]>0&&r[i]==possible[i])req|=1ull<<i;}
   for(int j=0;j<n;j++){U sign=req&support[j];int old=g[j].size();g[j].erase(remove_if(g[j].begin(),g[j].end(),[&](U s){return (s&sign)!=sign;}),g[j].end());if(g[j].empty())return;change|=old!=(int)g[j].size();}
   // Exceeding weighted budget already (sum of plane deficits; possible overcoverage not needed).
   int mnSum=0;vector<int>mn(n);for(int j=0;j<n;j++){int lo=100;for(U a:g[j])lo=min(lo,defc.at(a));mnSum+=mn[j]=lo;}
   if(mnSum>room)return;
   for(int j=0;j<n;j++){int old=g[j].size();g[j].erase(remove_if(g[j].begin(),g[j].end(),[&](U a){return defc.at(a)>room-mnSum+mn[j];}),g[j].end());if(g[j].empty())return;change|=old!=(int)g[j].size();}
   if(change)continue;
   for(int j=0;j<n;j++)if(g[j].size()==1)singleton.push_back({j,0});
   if(!singleton.empty())break;
   // Constrain each remaining group's possible gain with static and residual-layer integer duals.
   auto tighten=[&](const W&w){
    int tar=0;for(U a:w.layers)for(U b=a&live;b;b&=b-1)tar+=r[__builtin_ctzll(b)];
    vector<int>mx(n);int all=0;for(int j=0;j<n;j++){for(U a:g[j])mx[j]=max(mx[j],w.eval(a&live));all+=mx[j];}
    if(all<tar)return false;
    for(int j=0;j<n;j++){int lo=mx[j]-(all-tar);if(lo<=0)continue;int old=g[j].size();g[j].erase(remove_if(g[j].begin(),g[j].end(),[&](U a){return w.eval(a&live)<lo;}),g[j].end());if(g[j].empty())return false;change|=old!=(int)g[j].size();}
    return true;
   };
   for(auto&w:Wfix)if(!tighten(w))return;
   int maxR=*max_element(r.begin(),r.end());for(int l=2;l<=maxR;l++){W w;U a=0;for(int i=0;i<63;i++)if(r[i]>=l)a|=1ull<<i;w.layers.push_back(a);if(!tighten(w))return;}
   if(!change)break;
  }
  if(!singleton.empty()){
   auto rg=g;auto ri=idx;for(auto it=singleton.rbegin();it!=singleton.rend();++it){int j=it->first;U a=g[j][0];auto ei=edgeID.find(a);if(ei!=edgeID.end()){unsigned b=1u<<ei->second;if(edgemask&b)return;edgemask|=b;}
    for(U v=a;v;v&=v-1)r[__builtin_ctzll(v)]--;witness[idx[j]]=a;room-=defc.at(a);rg.erase(rg.begin()+j);ri.erase(ri.begin()+j);}
   dfs(move(rg),move(ri),r,room,edgemask);return;
  }
  int q=0;for(int j=1;j<n;j++)if(g[j].size()<g[q].size())q=j;
  auto gr=g[q];g.erase(g.begin()+q);int qid=idx[q];idx.erase(idx.begin()+q);
  if(n>3)sort(gr.begin(),gr.end(),[&](U a,U b){int ra=0,rb=0;for(U v=a;v;v&=v-1)ra+=max(0,r[__builtin_ctzll(v)]);for(U v=b;v;v&=v-1)rb+=max(0,r[__builtin_ctzll(v)]);return ra!=rb?ra>rb:a<b;});
  for(U a:gr){V d=r;for(U v=a;v;v&=v-1)d[__builtin_ctzll(v)]--;int eadd=0;auto ei=edgeID.find(a);if(ei!=edgeID.end())eadd=1u<<ei->second;witness[qid]=a;dfs(g,idx,d,room-defc.at(a),edgemask|eadd);if(yes)return;}
 }
};
int main(int ac,char**v){K=stoi(v[1]);M=stoi(v[2]);string charts=v[3],dir=ac>4?v[4]:".";delta=60*(M+1)-147*K;
 unsigned ce=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){P a{};a[i]=a[j]=1;U c=cv(a,1);edgeID[c]=ce++;}
 weights();ifstream f(dir+"/classes.txt");int d,w;while(f>>d>>w){P a;for(int&i:a)f>>i;do{U m=cv(a,d);cols.push_back(m);defc[m]=60-Wfix[0].eval(m);canon[m]=a;den[m]=d;assert(defc[m]>=0);}while(next_permutation(a.begin(),a.end()));}
 sort(cols.begin(),cols.end());assert(cols.size()==223559&&adjacent_find(cols.begin(),cols.end())==cols.end());cols.erase(remove_if(cols.begin(),cols.end(),[&](U a){return defc.at(a)>delta;}),cols.end());
 map<pair<U,U>,vector<U>>cache;
 ifstream fc(charts);int no=0;long long nodes=0;U first;while(fc>>first){vector<U>h(M);h[0]=first;for(int j=1;j<M;j++)fc>>h[j];U tight=0;
  for(int i=0;i<31;i++){int ct=0;for(U a:h)ct+=(a>>i)&1;assert(ct>=K);if(ct==K)tight|=1ull<<i;}
  vector<vector<U>>g;for(U a:h){auto key=make_pair(a,a&tight);if(!cache.count(key)){vector<U>x;for(U p:cols){U low=p&0x7fffffffull;if(!(low&~a)&&(low&key.second)==key.second)x.push_back(p);}cache.emplace(key,move(x));}g.push_back(cache[key]);}
  vector<int> ix(M);iota(ix.begin(),ix.end(),0);V r;for(int i=0;i<63;i++)r[i]=i<31?K:K-1;witness.assign(M,0);Test t;t.dfs(g,ix,r,delta,1u<<edgeID.at(cut));nodes+=t.nodes;
  cout<<no++<<" nodes "<<t.nodes<<" yes "<<t.yes<<endl;if(t.yes){vector<U>v=witness;v.push_back(cut);for(int i=0;i<63;i++){int z=0;for(U h:v)z+=h>>i&1;assert(z>=K);}cout<<"WITNESS "<<v.size()<<endl;for(U a:v){cout<<den[a];for(int i=0;i<6;i++)cout<<" "<<canon[a][i];cout<<endl;}return 0;}
 }cout<<"TOTAL "<<no<<" exact nodes "<<nodes<<" | all infeasible"<<endl;
}
