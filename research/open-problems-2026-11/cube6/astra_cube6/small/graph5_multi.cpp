#include <bits/stdc++.h>
using namespace std;using A=array<int,15>;int N,k,rad;
int pc(int m){return __builtin_popcount(m);}
int main(int ac,char**av){k=atoi(av[1]);N=atoi(av[2]);rad=N-(25*k+11)/12+1;if(rad>3){cerr<<"only up to 2 parallel cuts configured"<<endl;return 2;}
 vector<int>edges;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)edges.push_back(1<<i|1<<j);array<int,64>eid;for(int i=0;i<15;i++)eid[edges[i]]=i;
 int pw[16]={1};for(int i=1;i<=15;i++)pw[i]=pw[i-1]*rad;
 array<int,6>perm={0,1,2,3,4,5};vector<array<vector<int>,3>> tr;
 do{A map;for(int e=0;e<15;e++){int v=0;for(int i=0;i<6;i++)if(edges[e]>>i&1)v|=1<<perm[i];map[e]=eid[v];}
  array<vector<int>,3> tab;for(int q=0;q<3;q++)for(int m=0;m<pw[5];m++){int r=m,s=0;for(int j=0;j<5;j++){s+=(r%rad)*pw[map[5*q+j]];r/=rad;}tab[q].push_back(s);}tr.push_back(move(tab));}while(next_permutation(perm.begin(),perm.end()));
 vector<pair<int,int>> partition;array<int,6>labels{};auto make=[&](auto&&self,int i,int n)->void{
  if(i<6){for(int x=0;x<=n;x++){labels[i]=x;self(self,i+1,max(x+1,n));}return;}
  int m=0;for(int e=0;e<15;e++){int v=edges[e],a=__builtin_ctz(v),b=__builtin_ctz(v&(v-1));if(labels[a]==labels[b])m|=1<<e;}
  if(n<2||n>5)return;int f=n==2?k:n==3?(3*k+1)/2:n==4?(11*k+5)/6:(25*k+11)/12;partition.push_back({m,N-f});
 };make(make,1,1);
 vector<char>seen(pw[15],0);int all=0,good=0;
 for(int m=0;m<pw[15];m++){if(seen[m])continue;all++;int lo=m%pw[5],mid=m/pw[5]%pw[5],hi=m/pw[10];for(auto &s:tr)seen[s[0][lo]+s[1][mid]+s[2][hi]]=1;
  A g{};int r=m,E=0;for(int i=0;i<15;i++){g[i]=r%rad;r/=rad;E+=g[i];}if(E>N||16*E+12*(N-E)<31*k)continue;
  bool valid=true;for(auto [q,lim]:partition){int z=0;for(int s=q;s;s&=s-1)z+=g[__builtin_ctz(s)];if(z>lim){valid=false;break;}}
  if(!valid)continue;int asum=0,wsum=0,maxd=0;
  for(int x=1;x<32;x++){int cov=0;for(int i=0;i<15;i++)if(pc(edges[i]&x)==1)cov+=g[i];int d=max(0,k-cov);maxd=max(maxd,d);asum+=d;
   int t=pc(x);wsum+=d*(t==1||t==5?12:t==2||t==4?3:2);}
  if(maxd>N-E||asum>12*(N-E)||wsum>60*(N-E))continue;
  cout<<good++<<' '<<E;for(int z:g)cout<<' '<<z;cout<<'\n';
 }cerr<<"order "<<rad<<" all graph orbits "<<all<<" candidates "<<good<<endl;
}
