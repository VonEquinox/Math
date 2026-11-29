// Exact numerical-quota cover: one true label contributes <=C[r,j] in column j in its common Gamma-face r.
// All labels of the same face may be merged for this NECESSARY per-column relaxation: their sum still lies in that same face and stays <= S_j.
// If demand>10 maxFace then no width-11 witness can use repeated faces. Branch width exactly 11.
#include <bits/stdc++.h>
using namespace std;using I=long long;const int NE=1000;struct R{vector<int>C;array<I,32>p{};};int ne,nr;I M;vector<R>R0;array<I,32>d;vector<vector<int>>bad;array<int,NE>ct{},cj{};array<I,NE>cw{};array<I,32>uw{};vector<int>sol,found;long long nodes=0,leaves=0;bool halt=false;double cap;chrono::steady_clock::time_point start;
#include "polar_plucker_rank.hpp"
set<vector<int>> templates;long long ntempl=0;
bool dfs(vector<int>const&possible,array<I,32>const&q,int L,const Mat&mr){
 if(++nodes%4096==0&&cap>0&&chrono::duration<double>(chrono::steady_clock::now()-start).count()>cap){halt=true;return false;}I rem=accumulate(q.begin(),q.end(),I(0));
 if(!L){if(rem)return false;for(int i=0;i<ne;i++)if(!ct[i])return false;leaves++;vector<int>owner(ne,-1);for(int r:sol)for(int e:R0[r].C)if(ct[e]==1)owner[e]=r;for(int e=0;e<ne;e++)if(owner[e]>=0)for(int f:bad[e])if(owner[e]==owner[f])return false;auto sh=sol;sort(sh.begin(),sh.end());if(templates.count(sh)){ntempl++;return false;}found=sol;return true;}
 I threshold=rem-(L-1)*M;assert(threshold>0);vector<int>V;vector<I>gain(nr),top;array<int,NE>ct0{};array<I,32>sq{};array<int,32>cq{};
 for(int r:possible){Mat temp=mr;if(!tryFace(temp,r))continue;I g=0;auto N=uw;for(int e:R0[r].C)if(!ct[e])N[cj[e]]-=cw[e];for(int j=0;j<32;j++)g+=q[j]-max(N[j],q[j]-R0[r].p[j]);if(g<threshold)continue;gain[r]=g;V.push_back(r);top.push_back(g);
 for(int e:R0[r].C)if(!ct[e])ct0[e]++;for(int j=0;j<32;j++)if(q[j]&&R0[r].p[j]){sq[j]+=R0[r].p[j];cq[j]++;}}
 if((int)V.size()<L)return false;partial_sort(top.begin(),top.begin()+L,top.end(),greater<I>());/* no summed-marginal prune: complementary per-face value/support bottlenecks */
 int best=INT_MAX,pivot=-1,col=-1;for(int i=0;i<ne;i++)if(!ct[i]&&ct0[i]<best){best=ct0[i];pivot=i;if(!best)return false;}
 for(int j=0;j<32;j++)if(q[j]){if(sq[j]<q[j])return false;if(cq[j]<best){best=cq[j];col=j;pivot=-1;}}
 assert(best>0&&(pivot>=0||col>=0));vector<int> options;for(int r:V)if(pivot>=0?binary_search(R0[r].C.begin(),R0[r].C.end(),pivot):R0[r].p[col]>0)options.push_back(r);assert(options.size()==size_t(best));sort(options.begin(),options.end(),[&](int a,int b){return gain[a]!=gain[b]?gain[a]>gain[b]:a<b;});vector<char>ex(nr);
 for(int r:options){ex[r]=1;vector<int>A;for(int i:V)if(!ex[i])A.push_back(i);auto y=q;auto save=uw;for(int e:R0[r].C){if(!ct[e])uw[cj[e]]-=cw[e];ct[e]++;}for(int j=0;j<32;j++)y[j]=max(uw[j],q[j]-R0[r].p[j]);sol.push_back(r);Mat mm=mr;assert(tryFace(mm,r));if(dfs(A,y,L-1,mm))return true;sol.pop_back();for(int i:R0[r].C)ct[i]--;uw=save;if(halt)return false;}return false;}
int main(int ac,char**argv){cap=ac>1?atof(argv[1]):0;cin>>ne>>nr;assert(ne<=NE);for(I &v:d)cin>>v;bad.resize(ne);for(auto&b:bad){int k;cin>>k;b.resize(k);for(int&x:b)cin>>x;}R0.resize(nr);M=0;
 for(auto&r:R0){int k;cin>>k;r.C.resize(k);for(int&x:r.C)cin>>x;assert(is_sorted(r.C.begin(),r.C.end()));for(I&p:r.p)cin>>p;M=max(M,accumulate(r.p.begin(),r.p.end(),I(0)));}
 for(int e=0;e<ne;e++)cin>>cw[e];for(int e=0;e<ne;e++){cin>>cj[e];uw[cj[e]]+=cw[e];}assert(uw==d);assert(cin&&accumulate(d.begin(),d.end(),I(0))>11*M);vector<int>A(nr);iota(A.begin(),A.end(),0);start=chrono::steady_clock::now();if(accumulate(d.begin(),d.end(),I(0))>12*M){cout<<"NONE trivial fractional\n";return 0;}assert(ac>=4);{ifstream f(argv[3]);int n;f>>n;for(int i=0;i<n;i++){vector<int>v(12);for(auto&j:v)f>>j;assert(is_sorted(v.begin(),v.end()));templates.insert(v);}assert(f);}pRead(argv[2],nr);bool s=dfs(A,d,12,Mat{});cout<<(s?"SUPPORT":halt?"OPEN/TIMEOUT":"NONE")<<" identified-paired-geometrically-impossible "<<ntempl<<" Pluecker-rank-rejections "<<cutP<<" exact selected-subfamily joint branches "<<nodes<<" full cell/charge covers before private tests "<<leaves<<" capacity "<<M;for(int r:found)cout<<" "<<r;cout<<"\n";}
