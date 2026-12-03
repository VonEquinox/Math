#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
using namespace std;using U=uint64_t;using V=array<int,4>;int main(int ac,char**av){if(ac!=3){cerr<<"usage: "<<av[0]<<" BINARY_MODELS OUTPUT_PREFIX\n";return 2;}ifstream f(av[1]);int mods;if(!(f>>mods)||mods!=120)return 2;for(int m=0;m<mods;m++){int z,la[13],n[13],h[13][64],iv[256]{};for(int i=0;i<8;i++)f>>z;for(int i=0;i<13;i++){f>>la[i];iv[la[i]]=1;}for(int i=0;i<13;i++){f>>n[i];if(n[i]<=0||n[i]>=64)return 2;for(int j=0;j<n[i];j++)f>>h[i][j];}
map<V,int> cc; for(int r=0;r<13;r++){U M=(1ull<<n[r])-1,chi[256]{};for(int x=0;x<256;x++)for(int j=0;j<n[r];j++)if(__builtin_parity((unsigned)(x&h[r][j])))chi[x]|=1ull<<j;for(int a=1;a<256;a++)if(!iv[a])for(int b=a+1;b<256;b++)if(!iv[b]&&!iv[a^b]){int c=la[r]^a^b;if(c<=b||iv[c]||iv[a^c]||iv[b^c]||c==(a^b))continue;V v{0,a,b,c};bool can=1;for(int y:v){V w=v;for(int&i:w)i^=y;sort(w.begin(),w.end());if(w<v){can=0;break;}}if(!can)continue;
for(int k=0;k<(r<11?8:1);k++){U A=chi[a]^((k&1)?M:0),B=chi[b]^((k&2)?M:0),C=chi[c]^((k&4)?M:0);if((A^B^C)==0&&((A&B)|(A&C)|(B&C))==M){cc[v]|=1<<r;break;}}}}
string out=string(av[2])+to_string(m)+".txt";ofstream o(out);if(!o)return 2;int nums=0,ng=0;for(auto&p:cc){for(int x:p.first)o<<x<<" ";o<<p.second<<'\n';nums|=p.second;if(p.second&2047)ng++;}cout<<m<<" "<<cc.size()<<" "<<ng<<" "<<__builtin_popcount((unsigned)nums)<<" "<<__builtin_popcount((unsigned)(nums&2047))<<'\n';}
}
