// Exact positive-weight directed distances after zero-weight error generators have been quotiented out.
#include <bits/stdc++.h>
using namespace std;int plus3(int a,int b,int d){int r=0,w=1;for(int i=0;i<d;i++){r+=((a%3+b%3)%3)*w;a/=3;b/=3;w*=3;}return r;}
int main(int ac,char**av){int d;cin>>d;assert(d>=0&&d<=16);int n=1;for(int i=0;i<d;i++)n*=3;vector<int>g(35),cost(35);for(int j=0;j<35;j++)cin>>g[j]>>cost[j];int nd=(d+3)/4;int mp[4][81][35]={};for(int k=0,h=1;k<nd;k++,h*=81)for(int i=0;i<81;i++)for(int j=0;j<35;j++)mp[k][i][j]=h*plus3(i,(g[j]/h)%81,4);
 vector<unsigned char>dist(n,255);vector<vector<int>>v(256);dist[0]=0;v[0]={0};int seen=0,rad=0;
 for(int w=0;w<250;w++)for(int s:v[w]){if(dist[s]!=w)continue;seen++;rad=w;
   int *a=mp[0][s%81],*b=mp[1][(s/81)%81],*c=mp[2][(s/6561)%81],*e=mp[3][(s/531441)%81];for(int j=0;j<35;j++)if(cost[j]){int z=a[j]+b[j]+c[j]+e[j],nw=w+cost[j];if(dist[z]>nw){dist[z]=nw;v[nw].push_back(z);}}
 }
 assert(seen==n);cout<<"dimension "<<d<<" states "<<n<<" marked incidence covering radius "<<rad<<endl;if(ac>1){ofstream f(av[1],ios::binary);f.write((char*)dist.data(),n);}}
