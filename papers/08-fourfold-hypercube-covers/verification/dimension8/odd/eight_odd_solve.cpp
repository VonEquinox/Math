// For each compatible 6-label anchor, add three columns and count six-supports in constant time by their complementary triples.
#include <bits/stdc++.h>
#include <cassert>
using namespace std;using U=unsigned;using W=uint64_t;int iv[256],la[13],H[13][20],nh[13],pp[13][256],nn[13][256],S[9],mods[1009];int ONE[256],TWO[256],THREE[256];bool indep=0;
inline void add3(U& a,U&b,U c,U d){U az=~(a|b),bz=~(c|d);U e=(az&c)|(a&bz)|(b&d);b=(az&d)|(b&bz)|(a&c);a=e;}
int rk3(int r){U p[20]{},q[20]{};int rk=0;for(int x:S){U u=pp[r][x],v=nn[r][x];while(u|v){int i=__builtin_ctz(u|v);if(!p[i]){if(!(u>>i&1))swap(u,v);p[i]=u;q[i]=v;rk++;break;}if(u>>i&1)add3(u,v,q[i],p[i]);else add3(u,v,p[i],q[i]);}}return rk;}
int rk1009(int r){int p[20][20]{},rk=0;for(int x:S){int v[20];for(int i=0;i<nh[r];i++)v[i]=(pp[r][x]>>i&1)?1:1008;for(int i=0;i<nh[r];i++)if(v[i]){if(!p[i][i]){for(int j=i;j<nh[r];j++)p[i][j]=v[j]*mods[v[i]]%1009;rk++;break;}int c=v[i];for(int j=i;j<nh[r];j++)v[j]=(v[j]-c*p[i][j]%1009+1009)%1009;}}return rk;}
int main(int ac,char**av){ifstream f(av[1]),g(av[2]);if(ac>=4)indep=1;for(int i=1;i<1009;i++)for(int j=1;j<1009;j++)if(i*j%1009==1)mods[i]=j;for(int r=0;r<13;r++){f>>la[r];iv[la[r]]=1<<r;}for(int r=0;r<13;r++){f>>nh[r];for(int i=0;i<nh[r];i++){f>>H[r][i];for(int x=0;x<256;x++){if(__builtin_parity((unsigned)(H[r][i]&x)))nn[r][x]|=1<<i;else pp[r][x]|=1<<i;}}}
int count;g>>count;long long total=0,hit=0,left=0;for(int z=0;z<count;z++){int su=0;for(int i=0;i<6;i++){g>>S[i];su^=S[i];}assert(iv[su]);bool span[256]{},owner[256]{};int rep[256];for(int j=0;j<64;j++){int x=0;for(int i=0;i<6;i++)if(j>>i&1)x^=S[i];span[x]=true;}
for(int x=0;x<256;x++){rep[x]=255;for(int y=0;y<256;y++)if(span[y])rep[x]=min(rep[x],x^y);int a=0,b=0,c=0;for(int i=0;i<6;i++){a|=iv[su^S[i]^x];for(int j=0;j<i;j++){b|=iv[su^S[i]^S[j]^x];for(int k=0;k<j;k++)c|=iv[su^S[i]^S[j]^S[k]^x];}}ONE[x]=a;TWO[x]=b;THREE[x]=c;}
vector<int>V;for(int x=1;x<256;x++)if(rep[x]){bool ok=1;for(int i=0;i<6;i++)if(iv[x^S[i]])ok=0;if(ok)V.push_back(x);}
for(int i=0;i<(int)V.size();i++){int x=V[i];S[6]=x;for(int j=i+1;j<(int)V.size();j++){int y=V[j];if(rep[x]==rep[y]||iv[x^y])continue;S[7]=y;int h=iv[su]|ONE[x]|ONE[y]|TWO[x^y];for(int k=j+1;k<(int)V.size();k++){int v=V[k];if(iv[v^x]||iv[v^y]||rep[v]==rep[x]||rep[v]==rep[y]||rep[v]==rep[x^y])continue;S[8]=v;total++;int hm=h|ONE[v]|TWO[x^v]|TWO[y^v]|THREE[x^y^v];if(__builtin_popcount((unsigned)hm)<11)continue;hit++;bool ok=1;for(int r=0;r<13;r++)if((indep?rk1009(r):rk3(r))>8){ok=0;break;}if(ok){left++;for(int k:S)cout<<k<<' ';cout<<'\n';}}}}
 }cerr<<"anchors "<<count<<" all "<<total<<" eleven-six "<<hit<<" rank survivors "<<left<<" mod "<<(indep?1009:3)<<'\n';
}
