// Enumerate all integral signed B in the rational edge-to-triangle image, modulo S7,
// with sum B=L, sum ceil(negative part/2)<=e, and B+k in ternary edge image (necessary base check).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_set>
#include <vector>
using namespace std;using u64=uint64_t;using Z=array<signed char,35>;using Perm=array<int,7>;
int id[7][7][7],tri[35][3],xx[7][7],cap[8],K,L,E,maxnorm,testN;
vector<int> ts[8];vector<Perm> S5;vector<array<int,35>> map5;Z a{};long long invoked[8]{};int Pmax,Nmax;struct Hsh{size_t operator()(Z const&s)const{u64 v=1469598103934665603ULL;for(auto a:s)v=(v^(unsigned char)a)*1099511628211ULL;return v;}};
unordered_set<Z,Hsh> seen[8];
int triID(int a,int b,int c){return id[a][b][c];}
void init(){int t=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int k=j+1;k<7;k++){tri[t][0]=i;tri[t][1]=j;tri[t][2]=k;id[i][j][k]=id[i][k][j]=id[j][i][k]=id[j][k][i]=id[k][i][j]=id[k][j][i]=t;for(int n=k+1;n<=7;n++)ts[n].push_back(t);t++;}Perm G{0,1,2,3,4,5,6};do{array<int,35>m{};for(int t:ts[5])m[t]=id[G[tri[t][0]]][G[tri[t][1]]][G[tri[t][2]]];map5.push_back(m);S5.push_back(G);}while(next_permutation(G.begin(),G.begin()+5));}
Z canonical(int n){using Sig=array<array<signed char,5>,6>;array<Sig,7>s{};for(int i=0;i<n;i++){int c=0;for(int j=0;j<n;j++)if(j!=i){int u=0;auto&m=s[i][c++];for(int k=0;k<n;k++)if(k!=i&&k!=j)m[u++]=a[id[i][j][k]];sort(m.begin(),m.begin()+u);}sort(s[i].begin(),s[i].begin()+c);}Perm p{0,1,2,3,4,5,6};sort(p.begin(),p.begin()+n,[&](int i,int j){return s[i]!=s[j]?s[i]<s[j]:i<j;});Z best{};bool first=true;auto rec=[&](auto&&self,int i)->void{if(i==n){Z w{};for(int t:ts[n]){auto&f=tri[t];w[t]=a[id[p[f[0]]][p[f[1]]][p[f[2]]]];}if(first||w<best){best=w;first=false;}return;}int j=i+1;while(j<n&&s[p[i]]==s[p[j]])j++;do{self(self,j);}while(next_permutation(p.begin()+i,p.begin()+j));};rec(rec,0);return best;}
void expand(int n,int pos,int neg,int owe);
void visit(int n,int pos,int neg,int owe){invoked[n]++;if(n==7&&pos-neg!=L)return;Z w=canonical(n);if(!seen[n].insert(w).second)return;if(n==7){cout<<"potential";int su=0;for(int t=0;t<35;t++){cout<<' '<<(int)w[t];su+=w[t];}cout<<'\n';assert(su==L);return;}if(n==testN)return;expand(n,pos,neg,owe);}
void expand(int n,int pos,int neg,int owe){int lim=cap[n+1];auto en=[&](int p,int g,int o,auto f){int rem=lim-p-g;for(int w=-min({rem,Nmax-g,2*(E-o)});w<=min(rem,Pmax-p);w++){int h=max(0,-w);f(w,p+max(0,w),g+h,o+(h+1)/2);}};
// append y_i=6*x_{i,n}. Three triangle values on old labels 0,1,2 uniquely fix first three real edge variables.
 en(pos,neg,owe,[&](int A,int p1,int g1,int o1){en(p1,g1,o1,[&](int B,int p2,int g2,int o2){en(p2,g2,o2,[&](int C,int p3,int g3,int o3){int v=6*(A+B-C)-xx[0][1]-xx[0][2]+xx[1][2];if(v%2)return;xx[0][n]=xx[n][0]=v/2;xx[1][n]=xx[n][1]=6*A-xx[0][1]-v/2;xx[2][n]=xx[n][2]=6*B-xx[0][2]-v/2;a[id[0][1][n]]=A;a[id[0][2][n]]=B;a[id[1][2][n]]=C;
 auto last=[&](auto&&self,int j,int p,int g,int o)->void{if(j==n){visit(n+1,p,g,o);return;}int offsets[7],sm=0;for(int i=0;i<j;i++){int b=xx[i][j]-xx[0][j]+xx[i][n]-xx[0][n];if(b%6)return;offsets[i]=b/6;sm+=offsets[i];}int rem=lim-p-g;int lower=-min(rem,Nmax-g),upper=min(rem,Pmax-p);
 // Joint signed budgets for the whole new star give j*r+sum(offsets) in [-negativeAllowance,positiveAllowance].
 for(int r=lower;r<=upper;r++){if(j*r+sm>min(rem,Pmax-p)||j*r+sm < -min(rem,Nmax-g))continue;int pp=p,gg=g,oo=o;for(int i=0;i<j;i++){int u=r+offsets[i];pp+=max(0,u);gg+=max(0,-u);oo+=(max(0,-u)+1)/2;a[id[i][j][n]]=u;}if(pp+gg>lim||pp>Pmax||gg>Nmax||oo>E)continue;xx[j][n]=xx[n][j]=6*r-xx[0][j]-xx[0][n];self(self,j+1,pp,gg,oo);}};last(last,3,p3,g3,o3);});});});}
void seed(int p,int n,int lo,int sign,vector<int>const&G,int pp,int nn){if(!n){if(sign==1){seed(p,nn,0,-1,G,pp,nn);return;}if((pp-nn+10*K)%3)return;int owe=0,S=0,dt[5]{},ct[5][5]{};for(int t:ts[5]){int v=a[t];owe+=(max(0,-v)+1)/2;S+=v;auto&r=tri[t];for(int i:r)dt[i]+=v;for(int i:r)for(int j:r)if(i<j)ct[i][j]+=v;}if(owe>E)return;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)xx[i][j]=xx[j][i]=6*ct[i][j]-3*(dt[i]+dt[j])+2*S;visit(5,pp,nn,owe);return;}
 for(int j=lo;j<(int)ts[5].size();j++){int t=ts[5][j];if(sign<0&&a[t]>0)continue;bool ok=true;for(int g:G)if(map5[g][t]<t){ok=false;break;}if(!ok)continue;vector<int>h;for(int g:G)if(map5[g][t]==t)h.push_back(g);a[t]+=sign;seed(p,n-1,j,sign,h,pp,nn);a[t]-=sign;}}
int main(int ac,char**av){assert(ac>=4);K=atoi(av[1]);L=atoi(av[2]);E=atoi(av[3]);testN=ac>=5?atoi(av[4]):7;init();Pmax=L+2*E;Nmax=2*E;maxnorm=Pmax+Nmax;assert(Pmax>=0&&maxnorm<=55);for(int n=5;n<=7;n++)cap[n]=maxnorm*ts[n].size()/35;vector<int>g(120);iota(g.begin(),g.end(),0);for(int v=0;v<=cap[5];v++){for(int n=0;n<=min(v,Nmax);n++){int p=v-n;if(p>Pmax)continue;seed(p,p,0,1,g,p,n);}cerr<<"after5norm "<<v<<" base5 "<<seen[5].size()<<" base6 "<<seen[6].size()<<" full "<<seen[7].size()<<endl;}cout<<"SUMMARY "<<K<<' '<<L<<' '<<E<<" certified representations through "<<testN<<" seeds5 "<<seen[5].size()<<" fibers6 "<<seen[6].size()<<" integralB "<<seen[7].size()<<endl;}
