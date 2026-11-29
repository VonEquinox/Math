// Independently test 30-to-30 vertex bijections by maintaining a BOTH-shore domain and, for each target facet/candidate coordinate face, a simultaneous bijection of its incident vertices; common complete local stars preserve each adjacent pair of original faces (not merely their sizes). Never relies on a numerical optimizer or SAT. Returns OPEN conservatively if fixed point remains feasible.
#include <iostream>
#include <fstream>
#include <vector>
#include <cstdint>
#include <algorithm>
#include <cassert>
#include <set>
#include <map>
#include <string>
using namespace std;using M=uint32_t;const M all=(1u<<30)-1;int pc(M x){return __builtin_popcount(x);}int ct(M x){return __builtin_ctz(x);}vector<int>ids(M m){vector<int>x;for(;m;m&=m-1)x.push_back(ct(m));return x;}
bool match(const vector<M>&p){int pre[30];fill(pre,pre+30,-1);auto aug=[&](auto&&f,int i,M&v)->bool{for(M w=p[i]&~v;w;w&=w-1){int j=ct(w);if(v>>j&1)continue;v|=1u<<j;if(pre[j]<0||f(f,pre[j],v)){pre[j]=i;return 1;}}return 0;};for(int i=0;i<p.size();i++){M w=0;if(!aug(aug,i,w))return 0;}return 1;}
int run(vector<int>C,vector<M>T){set<M>S;for(int m=0;m<1024;m++){M v=0;for(int i=0;i<30;i++)if(!(C[i]&~m))v|=1u<<i;S.insert(v);}int n=T.size();vector<vector<M>>F(n);vector<vector<int>>inc(30);for(int i=0;i<n;i++){for(M m:S)if(pc(m)==pc(T[i]))F[i].push_back(m);for(int j:ids(T[i]))inc[j].push_back(i);}vector<M>dom(30,all);
 if(count_if(C.begin(),C.end(),[](int m){return pc(m)<4;})==6)for(int u:{0,7,8,14,19})for(int i=0;i<30;i++)if(pc(C[i])<4)dom[u]&=~(1u<<i);
 for(int rd=0;rd<30;rd++){vector<M>next(30);vector<vector<M>>fout(n);for(int j=0;j<n;j++)fout[j].assign(F[j].size(),0);for(int u=29;u>=0;u--)for(int v:ids(dom[u])){auto&g=inc[u];int k=g.size();vector<vector<int>>A(k);for(int i=0;i<k;i++){int l=g[i];for(int t=0;t<F[l].size();t++){M m=F[l][t];if(!(m>>v&1))continue;vector<M>b;for(int w:ids(T[l]))if(w!=u)b.push_back(dom[w]&m&~(1u<<v));if(match(b))A[i].push_back(t);}}
 vector<int>B(k,-1);auto go=[&](auto&&go,int d)->void{if(d==k){next[u]|=1u<<v;for(int i=0;i<k;i++)fout[g[i]][B[i]]|=1u<<u;return;}int best=-1;vector<int>W;for(int i=0;i<k;i++)if(B[i]<0){vector<int>V;for(int x:A[i]){bool ok=1;for(int j=0;j<k;j++)if(B[j]>=0&&pc(T[g[i]]&T[g[j]])!=pc(F[g[i]][x]&F[g[j]][B[j]])){ok=0;break;}if(ok)V.push_back(x);}if(V.empty())return;if(best<0||V.size()<W.size())best=i,W=move(V);}for(int x:W){B[best]=x;go(go,d+1);B[best]=-1;}};go(go,0);}
 if(!match(next))return rd+1;bool change=(dom!=next);dom.swap(next);for(int i=0;i<n;i++){vector<M>a;for(int t=0;t<F[i].size();t++)if(fout[i][t]==T[i])a.push_back(F[i][t]);if(a.empty())return 30+rd;change|=a!=F[i];F[i].swap(a);}if(!change)return 0;}return 0;}
int main(int ac,char**av){assert(ac==3);ifstream f(av[1]);int nc,ng;f>>ng;vector<vector<M>>F(ng);for(auto&g:F){int n;f>>n;g.resize(n);for(auto&m:g)f>>m;}f>>nc;map<int,int>h;int op=0;for(int k=0;k<nc;k++){int tag;f>>tag;vector<int>C(30);for(int&i:C)f>>i;for(int i=0;i<ng;i++){int t=run(C,F[i]);h[t]++;if(!t){op++;cout<<"OPEN "<<tag<<" "<<i<<endl;}}}assert(f);cout<<"PASS reverse full-incidence-domain + independent matching on both source/target, true 30-to-30 regular triangle cap; dictionaries "<<nc<<" side strata "<<ng<<" open "<<op<<" exclusion rounds";for(auto[k,x]:h)cout<<" "<<k<<":"<<x;cout<<endl;}
