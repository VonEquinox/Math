#include<bits/stdc++.h>
using namespace std;using U=uint32_t;const U UN=(U(1)<<30)-1;int pc(U x){return __builtin_popcount(x);}int ct(U x){return __builtin_ctz(x);}using Map=array<int,30>;vector<Map>G;vector<U>dom;vector<int>edge[900],from[30];int encode(int a,int b){return 30*a+b;}
using Cmp=array<U,30>;map<vector<int>,Cmp>cache;const Cmp& nextpairs(vector<int> v){
 sort(v.begin(),v.end());auto[it,f]=cache.try_emplace(v);if(!f)return it->second;Cmp&z=it->second;z.fill(0);if(v.empty()){for(int i=0;i<30;i++)z[i]=UN^(1u<<i);return z;}
 int b0=v[0];for(int b:v)if(edge[b].size()<edge[b0].size())b0=b;for(int g:edge[b0]){bool ok=1;for(int u:v)if(G[g][u/30]!=u%30)ok=0;if(!ok)continue;for(U d=dom[g];d;d&=d-1){int a=ct(d);z[a]|=1u<<G[g][a];}}return z;
}
bool fit(vector<int>v){if(v.size()<2)return true;auto&f=edge[v[0]];for(int g:f){bool y=true;for(int t:v)if(G[g][t/30]!=t%30)y=false;if(y)return true;}return false;}
struct State{int n[2]={2,4};int M[2][9][9];U used=0;State(){memset(M,-1,sizeof(M));}};struct Node{map<pair<int,int>,int>nx;vector<int>id;};vector<Node>T(1);int ng=0;long long calls=0,ass=0;vector<long long>hits;ofstream outs;
void dfs(int ni,State&S){calls++;for(int i:T[ni].id){hits[i]++;outs<<i<<" "<<S.n[0]<<" "<<S.n[1];for(int r=0;r<S.n[0];r++)for(int c=0;c<S.n[1];c++)outs<<" "<<S.M[0][r][c];outs<<"\n";}
 for(auto [st,nn]:T[ni].nx){auto[side,mask]=st;int no=1-side,n=S.n[side],m=S.n[no];vector<int>I;for(U s=mask;s;s&=s-1)I.push_back(ct(s));int a0=-1,ma=0;U prevmask=0;vector<int>old_j;
  for(int i=0;i<n;i++){U x=0;for(int j:I)if(S.M[side][i][j]>=0)x|=1u<<j;if(pc(x)>ma)ma=pc(x),a0=i,prevmask=x;}
  const Cmp* comp[9][9]{};for(int i:I)for(int j:I)if(i!=j){vector<int>x;for(int k=0;k<n;k++)if(S.M[side][k][i]>=0&&S.M[side][k][j]>=0)x.push_back(encode(S.M[side][k][i],S.M[side][k][j]));comp[i][j]=&nextpairs(move(x));}
  int zz[9];fill(zz,zz+9,-1);
  auto test=[&](int j,int x){for(int k:I)if(zz[k]>=0&&k!=j&&!( (*comp[j][k])[x]>>zz[k]&1))return false;return true;};
  auto grow=[&](auto&&grow,U used)->void{int best=-1;U bc=0;for(int i:I)if(zz[i]<0){U c=UN&~used;for(int k:I)if(zz[k]>=0)c&=(*comp[k][i])[zz[k]];if(!c)return;if(best<0||pc(c)<pc(bc)){best=i;bc=c;}}
   if(best>=0){for(U c=bc;c;c&=c-1){int v=ct(c);zz[best]=v;grow(grow,used|(1u<<v));zz[best]=-1;}return;}
   for(int i=0;i<n;i++){vector<int>v;for(int j:I)if(S.M[side][i][j]>=0)v.push_back(encode(S.M[side][i][j],zz[j]));if(!fit(move(v)))return;}
   U old=S.used;S.used=used;for(int j=0;j<m;j++)S.M[side][n][j]=S.M[no][j][n]=zz[j];S.n[side]++;dfs(nn,S);S.n[side]--;S.used=old;
  };
  if(ma<2){grow(grow,S.used);continue;}
  U mb=0;int v0=-1;for(int j:I)if(prevmask>>j&1){int x=S.M[side][a0][j];mb|=1u<<x;if(v0<0||from[x].size()<from[v0].size())v0=x;}
  for(int g:from[v0])if(!(mb&~dom[g])){U used=S.used;bool ok=true;for(int j:I)if(prevmask>>j&1){int k=G[g][S.M[side][a0][j]];if((used>>k&1)||!test(j,k)){ok=false;break;}used|=1u<<k;zz[j]=k;}if(ok)grow(grow,used);for(int j:I)zz[j]=-1;}
 }}
int main(int ac,char**av){assert(ac==6);outs.open(av[5]);ifstream f(av[1]),se(av[2]),pg(av[3]);int n;f>>n;for(int i=0;i<n;i++){G.emplace_back();dom.push_back(0);for(int k=0;k<30;k++){int x;f>>x;G[i][k]=x;if(x>=0)edge[encode(k,x)].push_back(i),from[k].push_back(i),dom[i]|=1u<<k;}}int id,p,q,s;while(pg>>id>>p>>q>>s){assert(id==ng++);int k=0;for(int j=0;j<s;j++){int side,m;pg>>side>>m;auto a=make_pair(side,m);if(!T[k].nx.count(a)){int v=T.size();T[k].nx[a]=v;T.emplace_back();}k=T[k].nx[a];}T[k].id.push_back(id);}hits.assign(ng,0);int n0,seeds;for(int i=0;i<180;i++)se>>n0;se>>seeds;int lim=atoi(av[4]);for(int i=0;i<seeds;i++){State S;for(int j=0;j<4;j++){int x,y;se>>x>>y;S.M[0][0][j]=S.M[1][j][0]=x;S.M[0][1][j]=S.M[1][j][1]=y;S.used|=(1u<<x)|(1u<<y);}if(lim>=0&&i>=lim)break;dfs(0,S);if(i%200==0)cerr<<"pure root "<<i<<" prefix visits "<<calls<<" compatibility cache "<<cache.size()<<" candidates "<<accumulate(hits.begin(),hits.end(),0LL)<<endl;}
 long long sd=accumulate(hits.begin(),hits.end(),0LL);cout<<"PASS pure co-spherical exterior swap necessity roots "<<(lim<0?seeds:min(lim,seeds))<<" shapes "<<ng<<" prefix visits "<<calls<<" maximal partial plants surviving "<<sd<<" chart classes "<<count_if(hits.begin(),hits.end(),[](long long v){return v>0;})<<endl;for(int i=0;i<ng;i++)if(hits[i])cout<<"may-open "<<i<<" "<<hits[i]<<"\n";}
