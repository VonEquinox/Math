// Priced true incidence column generation for a fixed cut graph. Disk binary layout: <QQ9bhx, sizes 28 >.
// Fractional discovery only uses floating point externally; initial and final pricing is integer-only.
#include<bits/stdc++.h>
using namespace std;using U=uint64_t;using I=int64_t;
#pragma pack(push,1)
struct Col{U w[2];int8_t v[9];int16_t cost;uint8_t pad;};
#pragma pack(pop)
static_assert(sizeof(Col)==28);U layers[4][2]{};int wt[]{720,120,48,36};
int generate(string filename,int lo){ifstream f(filename);string l;getline(f,l);vector<pair<array<int,9>,int>>V;while(getline(f,l)){istringstream g(l);array<int,9>b;int sz,val;for(int&x:b)g>>x;g>>sz>>val;if(val>=lo&&!(b[1]==0&&b[6]==0&&b[7]==1&&b[8]==1))V.push_back({b,val});}array<int,9>e{2,0,0,0,0,0,1,1,2};V.push_back({e,-1});I n=0;for(auto [b,weight]:V){do{Col c{};for(int i=0;i<9;i++)c.v[i]=b[i];int s[128]{};for(int z=1;z<128;z++){s[z]=s[z&(z-1)]+b[1+__builtin_ctz(z)];if(s[z]==b[0])c.w[z>>6]|=U(1)<<(z%64);}for(int j=0;j<4;j++)c.cost+=wt[j]*(__builtin_popcountll(c.w[0]&layers[j][0])+__builtin_popcountll(c.w[1]&layers[j][1]));assert(weight==-1||c.cost==weight);if(c.cost>=lo){fwrite(&c,sizeof(c),1,stdout);n++;}}while(next_permutation(b.begin()+1,b.end()));}cerr<<"catalog "<<n<<" min weight "<<lo<<"\n";return 0;}
int main(int ac,char**av){for(int s=1;s<128;s++){int k=__builtin_popcount((unsigned)s);k=min(k,8-k);layers[k-1][s>>6]|=U(1)<<(s%64);}if(string(av[1])=="write")return generate(av[2],atoi(av[3]));ifstream file(av[2],ios::binary);vector<Col>C;Col c;while(file.read((char*)&c,sizeof(c)))C.push_back(c);const int minweight=atoi(av[3]);ios::sync_with_stdio(false);cin.tie(nullptr);int g,k,m;
while(cin>>g>>k>>m){int p=__builtin_popcount((unsigned)g);U pos[2]{};int den=0;for(int s=1;s<128;s++){int i0=0,h=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++,i0++)if((g>>i0)&1)h+=(s>>i^s>>j)&1;int e=max(k-h,0);if(e){pos[s>>6]|=U(1)<<(s%64);int t=__builtin_popcount((unsigned)s);den+=wt[min(t,8-t)-1]*e;}}int lb=den-(m-p-1)*5040;vector<unsigned>ids;I pair=0;for(unsigned i=0;i<C.size();i++){auto &c=C[i];if(c.cost<lb)continue;int w=0;auto a=pos[0]&c.w[0],b=pos[1]&c.w[1];for(int j=0;j<4;j++)w+=wt[j]*(__builtin_popcountll(a&layers[j][0])+__builtin_popcountll(b&layers[j][1]));if(w>=lb){ids.push_back(i);pair+=w;}}cout<<lb<<' '<<ids.size()<<' '<<(lb>=minweight)<<'\n';for(int i:ids)cout<<i<<' ';cout<<endl;}
return 0;}
