// All affine-translation classes of mandatory-point-compatible high-area (4- or 6-label) supports of n8 all-odd model.
#include <bits/stdc++.h>
#include <cassert>
using namespace std;using U=unsigned;using L=uint64_t;int lam[13],inv[256];U chars[256],M;using T=array<int,6>;
inline L ky(U lo,U hi,int x){return (L(x)<<40)|(L(hi)<<20)|lo;}
inline int rank5(const T&t,int n){int s[8]={},r=0;for(int j=1;j<n;j++){int v=t[j];while(v){int i=__builtin_ctz((unsigned)v);if(!s[i]){s[i]=v;r++;break;}v^=s[i];}}return r;}
inline bool canon(const T&t,int n){for(int i=1;i<n;i++){T u;for(int j=0;j<n;j++)u[j]=t[j]^t[i];sort(u.begin(),u.begin()+n);for(int j=0;j<n;j++){if(u[j]<t[j])return 0;if(u[j]>t[j])break;}}return 1;}
int main(int ac,char**av){ifstream f(av[1]);ofstream out(av[2]);for(int r=0;r<13;r++){f>>lam[r];inv[lam[r]]=1;}int H[13][20]{},nh[13];for(int i=0;i<13;i++){f>>nh[i];for(int j=0;j<nh[i];j++)f>>H[i][j];}
for(int r=0;r<13;r++){int l=lam[r];M=(1u<<nh[r])-1;for(int v=0;v<256;v++){U m=0;for(int j=0;j<nh[r];j++)if(__builtin_parity((unsigned)(v&H[r][j])))m|=1u<<j;chars[v]=m;}
 set<T>four,six;unordered_map<L,vector<uint16_t>>mp;mp.reserve(140000);
 for(int a=1;a<256;a++)if(!inv[a])for(int b=a+1;b<256;b++)if(!inv[b]&&!inv[a^b]){
 int c=l^a^b;if(c>b&&!inv[c]&&!inv[a^c]&&!inv[b^c]){T t{0,a,b,c,0,0};if(rank5(t,4)==3&&canon(t,4)){for(int z=0;z<8;z++){U A=chars[a]^((z&1)?M:0),B=chars[b]^((z&2)?M:0),C=chars[c]^((z&4)?M:0);if((A^B^C)==0&&((A&B)|(A&C)|(B&C))==M){four.insert(t);break;}}}}
 for(int z=0;z<4;z++){U A=chars[a]^((z&1)?M:0),B=chars[b]^((z&2)?M:0);mp[ky(M^(A^B),M^(A&B),a^b^l)].push_back(uint16_t(a*256+b));}}
 for(int c=3;c<256;c++)if(!inv[c])for(int d=c+1;d<256;d++)if(!inv[d]&&!inv[c^d])for(int e=d+1;e<256;e++)if(!inv[e]&&!inv[c^e]&&!inv[d^e]){int v=c^d^e;for(int z=0;z<8;z++){U C=chars[c]^((z&1)?M:0),D=chars[d]^((z&2)?M:0),E=chars[e]^((z&4)?M:0);auto it=mp.find(ky(C^D^E,(C&D)|(C&E)|(D&E),v));if(it==mp.end())continue;
 for(int xy:it->second){int a=xy/256,b=xy%256;if(b>=c||inv[a^c]||inv[a^d]||inv[a^e]||inv[b^c]||inv[b^d]||inv[b^e])continue;T t{0,a,b,c,d,e};if(rank5(t,6)==5&&canon(t,6))six.insert(t);}}}
 for(auto&t:four){out<<r<<" 4";for(int i=0;i<4;i++)out<<" "<<t[i];out<<"\n";}for(auto&t:six){out<<r<<" 6";for(int i=0;i<6;i++)out<<" "<<t[i];out<<"\n";}cerr<<r<<" four "<<four.size()<<" six "<<six.size()<<'\n';}}
