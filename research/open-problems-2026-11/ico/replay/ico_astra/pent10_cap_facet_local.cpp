// Independent native-face-centered gluing audit of the 31-to-31 bijection.
// At every target facet choose a partial permutation of its vertices onto a genuine coordinate face;
// all its intersections with EVERY other target facet induce precisely matching candidate intersections.
// Only necessary conditions are used. If local fixed point not enough return OPEN, never credit it.
#include <algorithm>
#include <vector>
#include <array>
#include <cstdint>
#include <cassert>
#include <cstdlib>
#include <numeric>
#include <set>
#include <map>
#include <fstream>
#include <iostream>
using namespace std;using M=uint32_t;using VX=vector<M>; const M ALL=(1u<<31)-1;int pc(M s){return __builtin_popcount(s);}int bit(M s){return __builtin_ctz(s);}vector<int> ids(M s){vector<int>a;for(;s;s&=s-1)a.push_back(bit(s));return a;}
struct Target{VX T;vector<vector<int>> I;vector<vector<M>> local;vector<vector<int>> neighbors;Target(VX t):T(t){int nf=T.size();for(int i=0;i<nf;i++)I.push_back(ids(T[i]));for(int i=0;i<nf;i++){VX z;for(int j=0;j<nf;j++){M a=0;for(int k=0;k<I[i].size();k++)if(T[j]&(1u<<I[i][k]))a|=1u<<k;z.push_back(a);}local.push_back(z);vector<int>nn;for(int j=0;j<nf;j++)if(j!=i&&z[j])nn.push_back(j);sort(nn.begin(),nn.end(),[&](int k,int l){return pc(z[k])>pc(z[l]);});neighbors.push_back(nn);}}};
bool hall(const VX&x){array<int,31>p;p.fill(-1);auto aug=[&](auto&&f,int i,M&seen)->bool{for(M k=x[i]&~seen;k;k&=k-1){int j=bit(k);if(seen&(1u<<j))continue;seen|=1u<<j;if(p[j]<0||f(f,p[j],seen)){p[j]=i;return 1;}}return 0;};for(int i=0;i<x.size();i++){M seen=0;if(!aug(aug,i,seen))return 0;}return 1;}
int test(const Target&tg,const map<int,VX>&by){const auto&T=tg.T;int nf=T.size();vector<VX>D;for(M t:T){auto i=by.find(pc(t));if(i==by.end())return 1;D.push_back(i->second);}VX dom(31,ALL);for(int rd=1;rd<30;rd++){vector<VX>N(nf);vector<VX>top(nf,VX(31));for(int f=0;f<nf;f++){auto&X=tg.I[f];for(M m:D[f]){auto Y=ids(m);int d=Y.size();M full=(1u<<d)-1;int wi[31]={};for(int i=0;i<d;i++)wi[Y[i]]=1<<i;
 // Requirement for a neighboring facet with given intersection in f. Create a bool vector of all allowable exact intersection subsets inside m. Faces disjoint from f need at least a usable disjoint option too.
 vector<uint64_t>Ok(nf);bool bad=0;for(int j=0;j<nf;j++)if(j!=f){int z=pc(tg.local[f][j]);for(M y:D[j]){M b=m&y;if(pc(b)!=z)continue;int t=0;for(;b;b&=b-1)t|=wi[bit(b)];Ok[j]|=1ull<<t;}if(!Ok[j]){bad=1;break;}}if(bad)continue;
 // Permutation check, with all actual vertices and exact intersections. d<=6 for pentagonal caps.
 assert(d<=6);int a[6];iota(a,a+d,0);bool ok=0;do{bool b=1;for(int t=0;t<d;t++)if(!(dom[X[t]]&(1u<<Y[a[t]]))){b=0;break;}if(!b)continue;for(int j:tg.neighbors[f]){M mask=0;for(M q=tg.local[f][j];q;q&=q-1)mask|=1u<<a[bit(q)];if(!(Ok[j]&(1ull<<mask))){b=0;break;}}if(!b)continue;ok=1;for(int t=0;t<d;t++)top[f][X[t]]|=1u<<Y[a[t]];}while(next_permutation(a,a+d));if(ok)N[f].push_back(m);}if(N[f].empty())return rd;}
 VX nd=dom;for(int f=0;f<nf;f++)for(int v:tg.I[f])nd[v]&=top[f][v];if(!hall(nd))return rd;if(N==D&&nd==dom)return 0;N.swap(D);nd.swap(dom);}return 0;}
int main(int ac,char**av){assert(ac==4);ifstream f(av[1]);int nT;f>>nT;vector<Target>T;for(int i=0;i<nT;i++){int n;f>>n;VX t(n);for(auto&a:t)f>>a;T.emplace_back(t);}int ns;f>>ns;int ng=0,op=0;map<int,int>hist;for(int k=0;k<ns;k++){int tag,c[31];f>>tag;for(auto&v:c)f>>v;if(k%atoi(av[3])!=atoi(av[2]))continue;set<M>V;for(int z=1023;z>=0;z--){M s=0;for(int j=0;j<31;j++)if((c[j]&z)==c[j])s|=1u<<j;V.insert(s);}map<int,VX>by;for(M s:V)if(pc(s)>=3&&pc(s)<=6)by[pc(s)].push_back(s);for(int it=0;it<T.size();it++){int r=test(T[it],by);hist[r]++;if(!r){op++;cout<<"OPEN "<<tag<<" "<<it<<endl;}}ng++;}assert(f);cout<<"PASS independent facet-centered partial permutations with all-face intersections, sources "<<ng<<" physical cap strata "<<T.size()<<" residuals "<<op<<" rounds";for(auto[a,b]:hist)cout<<" "<<a<<":"<<b;cout<<endl;}
