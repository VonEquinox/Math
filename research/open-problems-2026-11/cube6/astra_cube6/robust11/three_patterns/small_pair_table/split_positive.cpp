/* Positive search only; repeated, pointed real five-dimensional covers extended by splitting one label's coefficient. Equal deficiency can be chosen for each of at most 32 outside-layer subsets of a row; physical enlarged cover is independently recomputed upon exit. */
#include <bits/stdc++.h>
using namespace std;using W=unsigned;using C=array<int,6>;using N=array<int,7>;
int K,M,X,kcap;long long nnode,cap;C c;map<W,pair<int,C>>dict;vector<W>input;
struct Opt{W m;int x;};
vector<vector<Opt>> base;
vector<int> used,ids,sol;mt19937 rng(686);int count(W m){return __builtin_popcount(m);}
bool go(vector<vector<Opt>>G,array<int,32> d,vector<int>H){
 if(++nnode>cap)return false;W act=0;for(int j=0;j<32;j++)if(d[j]>0)act|=1u<<j;
 if(!act){for(int h=0;h<H.size();h++){if(G[h].empty())return false;sol[H[h]]=G[h][0].x;}return true;}int n=G.size();if(n==0)return false;
 for(;;){bool ch=false;array<int,32>mx{};vector<W>sup(n);for(int i=0;i<n;i++){for(auto o:G[i])sup[i]|=o.m;if(!sup[i])return false;for(W v=sup[i]&act;v;v&=v-1)mx[__builtin_ctz(v)]++;}
 W must=0;for(int i=0;i<32;i++){if(mx[i]<d[i])return false;if(d[i]&&mx[i]==d[i])must|=1u<<i;}
 for(int i=0;i<n;i++){W t=sup[i]&must;if(t){auto &vv=G[i];int was=vv.size();vv.erase(remove_if(vv.begin(),vv.end(),[t](Opt o){return (o.m&t)!=t;}),vv.end());if(vv.empty())return false;if(vv.size()!=was)ch=true;}}if(ch)continue;
 int weights[32];for(int z=0;z<5;z++){int need=0;for(int j=0;j<32;j++){int dj=d[j];weights[j]=dj<=0?0:z==0?1:z==1?dj:z==2?120/(mx[j]-dj+1):z==3?dj*120/(mx[j]-dj+1):dj*dj;need+=weights[j]*dj;}
 vector<int>hi(n,0),scores[33];int sum=0;for(int i=0;i<n;i++){for(auto o:G[i]){int q=0;for(W t=o.m&act;t;t&=t-1)q+=weights[__builtin_ctz(t)];hi[i]=max(hi[i],q);scores[i].push_back(q);}sum+=hi[i];}
 if(sum<need)return false;int gap=sum-need;for(int i=0;i<n;i++){int w=0;for(int j=0;j<G[i].size();j++)if(scores[i][j]>=hi[i]-gap)G[i][w++]=G[i][j];if(w<G[i].size()){G[i].resize(w);ch=true;}}if(ch)break;}if(!ch)break;}
 int pick=0;for(int i=1;i<n;i++)if(G[i].size()<G[pick].size())pick=i;vector<Opt> v=G[pick];int row=H[pick];H.erase(H.begin()+pick);G.erase(G.begin()+pick);
 sort(v.begin(),v.end(),[act](Opt a,Opt b){return __builtin_popcount(a.m&act)>__builtin_popcount(b.m&act);});
 for(auto o:v){auto dd=d;for(W t=o.m&act;t;t&=t-1)dd[__builtin_ctz(t)]--;if(go(G,dd,H)){sol[row]=o.x;return true;}if(nnode>cap)return false;}return false;}
int main(int argc,char**av){K=atoi(av[1]);M=atoi(av[2]);cap=atoll(av[3]);ifstream cf(av[4]);ifstream in(av[5]);int d;unsigned long long tmp;
 while(cf>>d){array<int,5>a;for(int&v:a)cf>>v;cf>>tmp;do{W m=0;for(int v=1;v<32;v++){int z=0;for(int j=0;j<5;j++)if(v>>j&1)z+=a[j];if(z==d)m|=1u<<(v-1);}C c{};c[5]=2*d;for(int j=0;j<5;j++)c[j]=a[j],c[5]-=a[j];auto h=dict.insert({m,{d,c}});assert(h.second);}while(next_permutation(a.begin(),a.end()));}assert(dict.size()==2629);
 string line;int uid=0,tries=0;long long nodes=0;while(getline(in,line)){stringstream s(line);input.clear();W t;while(s>>t)input.push_back(t);int n=input.size(),kcut=M-n;if(kcut<0||kcut>K)continue;
 for(int pole=0;pole<6;pole++){vector<int>labs;for(int i=0;i<6;i++)if(i!=pole)labs.push_back(i);base.assign(n,{});for(int j=0;j<n;j++){auto [b,c]=dict.at(input[j]);map<int,W>m;for(int v=0;v<32;v++){int a=b;for(int j=0;j<5;j++)if(v>>j&1)a-=c[labs[j]];m[a]|=1u<<v;}for(auto [x,t]:m)base[j].push_back({t,x});}
 for(int label=0;label<5;label++){nnode=0;vector<int>H(n);iota(H.begin(),H.end(),0);array<int,32>need;need.fill(K-kcut);need[1<<label]=0;sol.assign(n,0);tries++;auto allowed=base;if(argc>6){assert(kcut==0);for(auto &vv:allowed)vv.erase(remove_if(vv.begin(),vv.end(),[label](Opt o){return (o.m>>(1<<label))&1;}),vv.end());}if(go(allowed,need,H)){cout<<"TRUE "<<K<<' '<<M<<' '<<uid<<' '<<pole<<' '<<label<<" trials "<<tries<<endl;for(int j=0;j<n;j++){auto [b,c]=dict.at(input[j]);N a{};for(int i=0;i<5;i++)a[i]=c[labs[i]];a[5]=sol[j];a[6]=c[pole]-sol[j];cout<<b;for(int v:a)cout<<' '<<v;cout<<endl;}for(int j=0;j<kcut;j++)cout<<"1 0 0 0 0 0 1 1\n";return 0;}nodes+=nnode;}
 }if(++uid%50==0)cerr<<"sample "<<uid<<" "<<tries<<" nodes "<<nodes<<endl;}cerr<<"NO AFFIRMATIVE on supplied sample only "<<uid<<" cases "<<tries<<" capped nodes "<<nodes<<endl;}
