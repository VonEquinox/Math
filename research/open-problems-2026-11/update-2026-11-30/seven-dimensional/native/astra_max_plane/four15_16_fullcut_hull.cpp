// Exact 4D 15/16-plane sevenfold covers with arbitrary cutoff in allowed true cuts. Cut edges on five labels can repeat at most 3 (folding leaves >=13 planes in dimension 3). Every proper noncut trace is contained in a maximal noncut trace. All tests integer; every YES includes genuine native masks.
#include <algorithm>
#include <array>
#include <vector>
#include <map>
#include <set>
#include <cstdint>
#include <cassert>
#include <iostream>
#include <fstream>
#include <unordered_map>
using namespace std;using u64=uint64_t;using A=array<int,10>;
int marked_points=0,marked_labels=0,pad=0;vector<int>face,cut;array<array<int,2>,10>ed;array<vector<int>,15>on;vector<array<int,10>>acts;long long nodes=0;map<int,unordered_map<u64,short>>memo;
int pop(int x){return __builtin_popcount((unsigned)x);}
int permute_graph(int g,A const&p){int z=0;for(int i=0;i<10;i++)z|=((g>>(2*i))&3)<<(2*p[i]);return z;}
u64 knock(u64 r,int m){for(int j=0;j<15;j++)if((m>>j&1)&&((r>>(3*j))&7))r-=u64(1)<<(3*j);return r;}
int solve(int n,u64 r){if(!r)return -2;if(n==0)return -1;auto&me=memo[n];auto it=me.find(r);if(it!=me.end())return it->second;++nodes;int f=-1,mx=0,sum=0,must=0,need=0;for(int j=0;j<15;j++){int v=(r>>(3*j))&7;sum+=v;if(v>n)return me[r]=-1;if(v)need|=1<<j;if(v==n)must|=1<<j;if(v>mx||(v==mx&&v&&on[j].size()<on[f].size()))f=j,mx=v;}assert(f>=0);if(sum>6*n)return me[r]=-1;vector<pair<int,int>>op;for(int i:on[f])if((face[i]&must)==must && !(face[i]&marked_points&~need)){int v=pop(face[i]&need);if(sum-v<=6*(n-1))op.push_back({-v,i});}sort(op.begin(),op.end());for(auto [v,i]:op){u64 rr=knock(r,face[i]);if(solve(n-1,rr)!=-1)return me[r]=i;}return me[r]=-1;}
int main(int ac,char**av){assert(ac==7);int m=atoi(av[4]),clo=atoi(av[5]),chi=atoi(av[6]);assert(m==15||m==16);assert(0<=clo&&clo<=chi&&chi<=14);if(ac>3){marked_labels=atoi(av[3]);for(int i=0;i<5;i++)if(marked_labels>>i&1){int s=i<4?(1<<i):15;marked_points|=1<<(s-1);}}ifstream f(av[1]);int z;while(f>>z)face.push_back(z);assert(!face.empty());while(pad<(int)face.size()&&(face[pad]&marked_points))pad++;assert(pad<face.size());for(int i=0;i<face.size();i++)for(int j=0;j<15;j++)if(face[i]>>j&1)on[j].push_back(i);int id=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){ed[id++]={i,j};int h=0;for(int x=1;x<16;x++)if((x>>i^x>>j)&1)h|=1<<(x-1);cut.push_back(h);}array<int,5>p{0,1,2,3,4};do{int pp=0;for(int i=0;i<5;i++)if(marked_labels>>i&1)pp|=1<<p[i];if(pp!=marked_labels)continue;A a;for(int j=0;j<10;j++){int u=p[ed[j][0]],v=p[ed[j][1]];if(u>v)swap(u,v);a[j]=find(ed.begin(),ed.end(),array<int,2>{u,v})-ed.begin();assert(a[j]<10);}acts.push_back(a);}while(next_permutation(p.begin(),p.end()));vector<unsigned char>seen(1<<20);array<array<int,4>,15>res{};ofstream out(av[2]);
 for(int g=0;g<(1<<20);g++){if(seen[g])continue;int c=0;A w;for(int i=0;i<10;i++)c+=w[i]=(g>>(2*i))&3;if(c<clo||c>chi||*max_element(w.begin(),w.end())>m-13)continue;set<int>orb;for(auto&a:acts)orb.insert(permute_graph(g,a));assert(*orb.begin()==g);for(int o:orb)seen[o]=1;int n=m-c;u64 r=0;array<int,15>cc{};for(int j=0;j<15;j++){int k=0;for(int i=0;i<10;i++)k+=w[i]*((cut[i]>>j)&1);cc[j]=k;r|=u64(max(0,7-k))<<(3*j);}bool over=false;for(int j=0;j<15;j++)if((marked_points>>j&1)&&cc[j]>7)over=true;int ans=over?-1:solve(n,r);bool yes=ans!=-1;res[c][0]++;res[c][1]+=orb.size();res[c][2]+=yes;res[c][3]+=yes*orb.size();out<<c<<' '<<g<<' '<<orb.size()<<' '<<yes;
 if(yes){for(int i=n;i;i--){int k=solve(i,r);if(k==-2)k=pad;assert(k>=0);out<<' '<<face[k];r=knock(r,face[k]);for(int j=0;j<15;j++)cc[j]+=(face[k]>>j)&1;}assert(!r&&*min_element(cc.begin(),cc.end())>=7);for(int j=0;j<15;j++)if(marked_points>>j&1)assert(cc[j]==7);}out<<'\n';}
 for(int i=clo;i<=chi;i++){cerr<<i;for(int v:res[i])cerr<<' '<<v;cerr<<'\n';}cerr<<"memo residuals "<<nodes<<endl;}
