#include <bits/stdc++.h>
using namespace std;using P=array<int,7>;using U=uint64_t;
int main(){vector<int>S,E;for(int m=1;m<128;m++)if(__builtin_popcount(m)<=3)S.push_back(m);for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)E.push_back((1<<a)|(1<<b));
 ifstream c("classes.txt");ofstream bin("nonedge.bin",ios::binary),table("nonedge_planes.txt");int d,wt,n=0;while(c>>d>>wt){P a;for(int&x:a)c>>x;do{
  U m=0;for(int i=0;i<63;i++){int s=S[i],v=0;for(int j=0;j<7;j++)if(s>>j&1)v+=a[j];if(v==d)m|=1ull<<i;}if(__builtin_popcountll(m)==32)continue;bin.write((char*)&m,sizeof(m));
  table<<d;for(int x:a)table<<" "<<x;table<<"\n";n++;
 }while(next_permutation(a.begin(),a.end()));}assert(n==223538);
 map<int,int> inv;for(int i=0;i<21;i++)inv[E[i]]=i;int gs[6][21];for(int h=0;h<6;h++)for(int i=0;i<21;i++){
   int a=E[i];if(((a>>h)^(a>>(h+1)))&1)a^=3<<h;gs[h][i]=inv[a];}
 vector<char> seen(1<<21);int cnt=0;
 for(int m=0;m<(1<<21);m++){if(seen[m])continue;int adj[7]={};for(int j=0;j<21;j++)if(m>>j&1)for(int a=0;a<7;a++)if(E[j]>>a&1)adj[a]|=E[j]^(1<<a);bool girth=true;for(int i=0;i<7;i++)for(int j=0;j<i;j++){int c=adj[i]&adj[j];if(__builtin_popcount(c)>=2||(c&&(adj[i]>>j&1)))girth=false;}if(!girth)continue;vector<int>o={m};seen[m]=1;
   for(int k=0;k<(int)o.size();k++)for(int h=0;h<6;h++){int t=0;for(int z=o[k];z;z&=z-1)t|=1<<gs[h][__builtin_ctz(z)];if(!seen[t]){seen[t]=1;o.push_back(t);}}
   cout<<cnt++<<" "<<m<<" "<<__builtin_popcount(m)<<" "<<o.size()<<endl;
 }
}
