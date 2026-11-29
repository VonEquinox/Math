#include <array>
#include <vector>
#include <algorithm>
#include <set>
#include <map>
#include <iostream>
#include <cassert>
#include <cstdint>
using namespace std;using B=uint32_t;using U=uint64_t;
struct Candidate{B f;U allowed;int sz,slack;B nodes;};
struct FSet{B f,nodes;int sz;};
vector<FSet>C;
struct Chart{int T[3],shared[3];};
vector<Chart>G;
pair<int,int>K6[30],E[30];int nv;
U ed[64],from[64];int deg[64];
const int pid[3][3]={{0,2,1},{2,0,0},{1,0,0}};
int pop(U v){return __builtin_popcountll(v);}
U reach(U c,const vector<U>&D){
 U r=c,prev;
 do{
  prev=r;
  for(U z=prev;z;z&=z-1)r|=D[__builtin_ctzll(z)];
 }while(r!=prev);
 return r;
}
void make_candidates(vector<vector<Candidate>>& lists,int b){
 U root=1ull<<b;
 for(auto [m,ns,k]:C){
  vector<U> A(nv);U V=root;
  for(B r=m;r;r&=r-1){
   int j=__builtin_ctz(r);auto [a,b]=E[j];A[a]|=1ull<<b;A[b]|=1ull<<a;V|=(1ull<<a)|(1ull<<b);
  }
  U comp0=reach(root,A);U cy=0;
  for(U t=V;t;){int x=__builtin_ctzll(t);U P=reach(1ull<<x,A);t&=~P;
   int cnt=0;
   for(U z=P;z;z&=z-1)cnt+=pop(A[__builtin_ctzll(z)]);
   if(cnt==2*pop(P)){assert(!cy);cy=P;}
   else assert(cnt==2*(pop(P)-1));
  }
  int mn=k-(bool(root&cy));
  for(int w=mn;w<=5;w++){
   if(w<2)continue;
   // Reaching five using four short shapes + true b requires the
   // quadrangular-pyramid equality. Three original successes meet b.
   if(w==4&&k==5&&pop(A[b])<3)continue;
   U J=(w==mn?(comp0|cy):V)&~root;
   lists[w].push_back({m,J,k,w-mn,ns});
  }
 }
 for(int m=2;m<=5;m++)std::sort(lists[m].begin(),lists[m].end(),[](auto x,auto y){return x.sz>y.sz;});
}
int seen[100][6],passed[100][6];
long long checked=0,legal_pivot=0;
bool choose(int id,const vector<vector<Candidate>>&D,array<B,3>&F){
 auto &g=G[id];int I[3]={0,1,2};
 sort(I,I+3,[&](int i,int j){return D[g.T[i]].size()<D[g.T[j]].size();});
 int t[3];for(int i=0;i<3;i++)t[i]=g.T[I[i]];
 int e01=g.shared[pid[I[0]][I[1]]], e02=g.shared[pid[I[0]][I[2]]],e12=g.shared[pid[I[1]][I[2]]];
 if(D[t[2]].empty()||D[t[1]].empty()||D[t[0]].empty())return false;
 int ma=D[t[2]][0].sz,m0=D[t[1]][0].sz;
 for(auto a:D[t[0]]){
  if(a.sz+m0+ma<11)break;
  for(auto b:D[t[1]]){
   if(a.sz+b.sz+ma<11)break;
   if(a.f&b.f)continue;
   int v01=max(0,e01-a.slack-b.slack);U p=a.allowed&b.allowed;
   if(pop(p)<v01)continue;
   B u=a.f|b.f;
   for(auto c:D[t[2]]){
    if(a.sz+b.sz+c.sz<11)break;
    if(c.f&u|| (a.nodes|b.nodes|c.nodes)!=63)continue;
    ++checked;
    int v02=max(0,e02-a.slack-c.slack),v12=max(0,e12-b.slack-c.slack);
    U q=a.allowed&c.allowed,r=b.allowed&c.allowed;
    if(pop(q)<v02||pop(r)<v12)continue;
    if(pop(p|q)<v01+v02||pop(p|r)<v01+v12||pop(q|r)<v02+v12||pop(p|q|r)<v01+v02+v12)continue;
    ++legal_pivot;
    F[I[0]]=a.f;F[I[1]]=b.f;F[I[2]]=c.f;
    return true;
   }
  }
 }
 return false;
}
int main(){
 for(auto &p:K6)cin>>p.first>>p.second;
 int n;cin>>n;
 for(int i=0;i<n;i++){
  B F,N=0;cin>>F;
  for(B U=F;U;U&=U-1){auto [a,b]=K6[__builtin_ctz(U)];N|=(1u<<a)|(1u<<b);}
  C.push_back({F,N,__builtin_popcount(F)});
 }
 cin>>n;G.resize(n);
 for(auto &g:G){for(int &x:g.T)cin>>x;for(int &x:g.shared)cin>>x;}
 int m;cin>>m;long long ok=0;
 for(int k=0;k<m;k++){
  int w;cin>>w>>nv;
  int wx=w==20?0:w==22?1:w==26?2:w==28?3:4;
  fill(deg,deg+nv,0);
  for(auto &f:E){cin>>f.first>>f.second;deg[f.first]++;deg[f.second]++;}
  for(int b=0;b<nv;b++)if(deg[b]>=2){
   vector<vector<Candidate>>D(6);
   make_candidates(D,b);
   for(int id=0;id<int(G.size());id++){
    seen[id][wx]++;
    array<B,3>F;
    if(!choose(id,D,F))continue;
    ++ok;passed[id][wx]++;
    cout<<id<<" "<<k<<" "<<b<<" "<<F[0]<<" "<<F[1]<<" "<<F[2]<<"\n";
   }
  }
 }
 int charts=0;
 for(int i=0;i<int(G.size());i++){
  int s=0;
  cerr<<i<<":";
  for(int j=0;j<5;j++){cerr<<" "<<passed[i][j]<<"/"<<seen[i][j];s+=passed[i][j];}
  cerr<<"\n";
  charts+=(s>0);
 }
 cerr<<"true F-shape cuts combinations checked "<<checked<<" root/chart leftover "<<ok<<" signed chart envelopes "<<charts<<"\n";
}
