// Exact bounded-width cover with rational capacities + optional true private-pair determinants at leaves.
// If the total certified demand >10, eleven-slot covers cannot contain duplicates, since deleting one would leave a forbidden ten-cover.
#include <bits/stdc++.h>
using namespace std;using I=long long;constexpr int NE=1200,NR=5000;struct R{vector<int>cells,heavy;};int ne,nr;I den;vector<R>R0;vector<vector<int>>bad;vector<I>w;array<int,NE>ct{};vector<int>sol,best;long long nodes=0,leaves=0;double cap;bool refined=true,halt=false;chrono::steady_clock::time_point start;
bool dfs(const vector<int>&available,int L,I rem){
 if(++nodes%4096==0&&cap>0&&chrono::duration<double>(chrono::steady_clock::now()-start).count()>cap){halt=true;return false;}
 if(!L){for(int i=0;i<ne;i++)if(!ct[i])return false;leaves++;if(refined){vector<int>own(ne,-1);for(int r:sol)for(int e:R0[r].cells)if(ct[e]==1)own[e]=r;for(int a=0;a<ne;a++)if(own[a]>=0)for(int b:bad[a])if(own[a]==own[b])return false;}best=sol;return true;}
 I req=rem-(L-1)*den;assert(req>0);vector<int>av;array<int,NE>cover{};vector<I>g(nr);vector<I>top;for(int r:available){I v=0;for(int e:R0[r].heavy)if(!ct[e])v+=w[e];if(v<req)continue;av.push_back(r);g[r]=v;top.push_back(v);for(int e:R0[r].cells)if(!ct[e])cover[e]++;}
 if((int)av.size()<L)return false;partial_sort(top.begin(),top.begin()+L,top.end(),greater<I>());I total=accumulate(top.begin(),top.begin()+L,I(0));if(total<rem)return false;
 int e=-1,m=INT_MAX;for(int i=0;i<ne;i++)if(!ct[i]&&(cover[i]<m||(cover[i]==m&&e>=0&&w[i]>w[e]))){m=cover[i];e=i;if(!m)return false;}assert(e>=0);
 vector<int>options;for(int r:av)if(binary_search(R0[r].cells.begin(),R0[r].cells.end(),e))options.push_back(r);assert(m==(int)options.size());sort(options.begin(),options.end(),[&](int a,int b){return g[a]!=g[b]?g[a]>g[b]:a<b;});
 // Partition by the first selected option. Later options remain possible after selecting current r.
 vector<char>ex(nr);for(int r:options){ex[r]=1;vector<int>A;A.reserve(av.size());for(int x:av)if(!ex[x])A.push_back(x);for(int u:R0[r].cells)ct[u]++;sol.push_back(r);if(dfs(A,L-1,rem-g[r]))return true;sol.pop_back();for(int u:R0[r].cells)ct[u]--;if(halt)return false;}return false;
}
int main(int ac,char**arg){cap=ac>=2?atof(arg[1]):0;refined=ac<3||string(arg[2])!="ordinary";cin>>ne>>nr>>den;assert(ne<=NE&&nr<=NR);w.resize(ne);bad.resize(ne);for(int i=0;i<ne;i++){int k;cin>>w[i]>>k;bad[i].resize(k);for(int&x:bad[i])cin>>x;}R0.resize(nr);for(auto&r:R0){int k;cin>>k;r.cells.resize(k);I a=0;for(int&x:r.cells){cin>>x;if(w[x])r.heavy.push_back(x);a+=w[x];}assert(a<=den&&is_sorted(r.cells.begin(),r.cells.end()));}I demand=accumulate(w.begin(),w.end(),I(0));assert(cin&&10*den<demand&&demand<=11*den);start=chrono::steady_clock::now();vector<int>A(nr);iota(A.begin(),A.end(),0);bool s=dfs(A,11,demand);cout<<(s?"SUPPORT":halt?"OPEN/TIMEOUT":"NONE")<<" nodes "<<nodes<<" full covers tested "<<leaves<<" refined "<<refined;for(int r:best)cout<<" "<<r;cout<<"\n";}
