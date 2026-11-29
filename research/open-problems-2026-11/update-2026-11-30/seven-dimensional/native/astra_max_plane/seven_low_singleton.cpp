// Necessary test for ANY hidden row whose true harmonic weight < cutoff in a (7,19) multicover. All its other rows must be unit.
#include<bits/stdc++.h>
using namespace std;using U=uint64_t;using LL=long long;
int main(int ac,char**av){ifstream all(av[1]);string l;getline(all,l);int cut=atoi(av[2]),g=atoi(av[3]),p=__builtin_popcount((unsigned)g),rho[128]{},layer[128]{},wt[]{720,120,48,36},ws=0;
for(int s=1;s<128;s++){int a=__builtin_popcount((unsigned)s);layer[s]=min(a,8-a)-1;int jj=0,q=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++,jj++)if(g>>jj&1)q+=(s>>i^s>>j)&1;rho[s]=max(0,7-q);ws+=rho[s]*wt[layer[s]];}int lb=ws-(18-p)*5040;assert(cut<=1596);
ifstream pd(av[4]);using Y=array<LL,128>;vector<Y>P,cap;vector<vector<LL>>tot;vector<array<array<LL,57>,4>>prefix;vector<LL>targets;while(getline(pd,l)){istringstream f(l);Y y{};LL tt,src=0;f>>tt;for(int s=1;s<128;s++){f>>y[s];src+=y[s]*rho[s];}P.push_back(y);targets.push_back(tt);
array<vector<LL>,4>layers;for(int s=1;s<128;s++)layers[layer[s]].push_back(y[s]);array<array<LL,57>,4>V{};for(int j=0;j<4;j++){sort(layers[j].begin(),layers[j].end(),greater<LL>());for(int i=0;i<(int)layers[j].size();i++)V[j][i+1]=V[j][i]+layers[j][i];}prefix.push_back(V);}
assert(!P.empty());vector<array<LL,4096>> table(P.size());for(int k=0;k<P.size();k++)for(int j=0;j<16;j++)for(int b=1;b<256;b++)table[k][j*256+b]=table[k][j*256+(b&(b-1))]+P[k][8*j+__builtin_ctz((unsigned)b)];
// Check every input right hand side against all unit noncut rows, not a linprog status. Wedge unlabelled row appended below.
vector<pair<array<int,9>,int>>orbs;vector<LL>m(P.size());auto eval=[&](array<U,2>const&b,int k){LL z=0;const unsigned char*c=(const unsigned char*)b.data();for(int j=0;j<16;j++)z+=table[k][j*256+c[j]];return z;};auto mask=[&](array<int,9>const&a){array<U,2>b{};int z[128]{};for(int s=1;s<128;s++){z[s]=z[s&(s-1)]+a[1+__builtin_ctz((unsigned)s)];if(z[s]==a[0])b[s>>6]|=U(1)<<(s%64);}return b;};
while(getline(all,l)){istringstream f(l);array<int,9>a;int sz,w;for(int&x:a)f>>x;f>>sz>>w;if(a[1]==0&&a[6]==0&&a[7]==1&&a[8]==1)continue;if(w==5040){do{auto b=mask(a);for(int k=0;k<P.size();k++)m[k]=max(m[k],eval(b,k));}while(next_permutation(a.begin()+1,a.end()));}else if(w>=lb&&w<cut)orbs.push_back({a,w});}
array<int,9>wd={2,0,0,0,0,0,1,1,2};auto ww=mask(wd);int weight=0;for(int s=1;s<128;s++)if(ww[s>>6]>>(s%64)&1)weight+=wt[layer[s]];if(weight>=lb&&weight<cut)orbs.push_back({wd,weight});
for(int k=0;k<P.size();k++){LL v=0;for(int s=1;s<128;s++)v+=P[k][s]*rho[s];assert(v-(18-p)*m[k]==targets[k]);}
LL visited=0,rem=0;int oc=0;for(auto [a,w]:orbs){auto b=mask(a);int ts[4]{};for(int s=1;s<128;s++)if(b[s>>6]>>(s%64)&1)ts[layer[s]]++;
bool good=true;for(int k=0;k<P.size();k++){LL z=0;for(int l=0;l<4;l++)z+=prefix[k][l][ts[l]];if(z<targets[k]){good=false;break;}}if(!good)continue;oc++;
do{visited++;b=mask(a);bool ok=true;for(int k=0;k<P.size();k++)if(eval(b,k)<targets[k]){ok=false;break;}if(ok){rem++;if(rem<40000){for(int j:a)cout<<j<<' ';cout<<'\n';}}}while(next_permutation(a.begin()+1,a.end()));}
cerr<<"graph "<<g<<" harmonic-lb "<<lb<<" tail-orbits "<<orbs.size()<<" bound-orbits "<<oc<<" visited "<<visited<<" left "<<rem<<'\n';}
