// Joint real height necessities with split-prime rank pruning. Its leaf keys consist exclusively of indices of ACTUAL original equations; ignoring further equations dependent mod 211 keeps a superset of all real directions, including any unbounded coefficients. Independent order, prime and redundant-equation convention versus Python full-stack algorithm.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;
struct M {U a[3]{}; bool any()const{return a[0]|a[1]|a[2];}int take(){for(int j=0;j<3;j++)if(a[j]){int k=__builtin_ctzll(a[j]);a[j]&=a[j]-1;return j*64+k;}return -1;}void put(int i){a[i/64]|=1ull<<(i%64);}friend M operator&(M x,M y){for(int j=0;j<3;j++)x.a[j]&=y.a[j];return x;}};
constexpr int P=211;int n,m,nr,iv[P],w[192],tab[24][256],v[1024][6];M dis[192],cross1[192];vector<int>ids[192];int ws(M x){int t=0;for(int i=0;i<24;i++)t+=tab[i][(x.a[i/8]>>(8*(i%8)))&255];return t;}
struct B{short a[6][6]{},ix[6]{};int rk=0;bool add(int i){int d[6];copy(v[i],v[i]+n,d);for(int k=0;k<n;k++)if(d[k]){if(a[k][k]){int f=d[k];for(int j=k;j<n;j++)d[j]=(d[j]-f*a[k][j])%P;if(d[k]<0)d[k]+=P;}else{int f=iv[(d[k]+P)%P];for(int j=k;j<n;j++)a[k][j]=((d[j]+P)*f)%P;ix[rk++]=i;return rk<n;}}return true;}};
set<array<short,6>> cert;long long nodes=0,leaves=0;void dfs(M x,M y,int l,int r,const B&bb){nodes++;if(l<=0){if(r<=0){leaves++;array<short,6>z;z.fill(-1);copy(bb.ix,bb.ix+bb.rk,z.begin());sort(z.begin(),z.begin()+bb.rk);cert.insert(z);}else dfs(y,M{},r,0,bb);return;}if(ws(x)<l||ws(y)<r)return;
 while(x.any()){int i=x.take();B c=bb;bool live=true;for(int j:ids[i])if(!c.add(j)){live=false;break;}if(live)dfs(x&dis[i],y&cross1[i],l-w[i],r,c);}}
int main(){cin>>n>>m>>nr;assert(n<=6&&m<=192&&nr<=1024);for(int k=1;k<P;k++){int j=1;while(k*j%P!=1)j++;iv[k]=j;}for(int i=0;i<nr;i++)for(int j=0;j<n;j++)cin>>v[i][j];unsigned masks[192];M all;
 for(int i=0;i<m;i++){int k;cin>>masks[i]>>k;w[i]=__builtin_popcount(masks[i])-3;assert(w[i]>0);all.put(i);while(k--){int j;cin>>j;ids[i].push_back(j);}}
 for(int i=0;i<m;i++)for(int j=0;j<m;j++){int z=__builtin_popcount(masks[i]&masks[j]);if(!z)dis[i].put(j);if(z<=1)cross1[i].put(j);}
 for(int i=0;i<24;i++)for(int x=1;x<256;x++){int j=__builtin_ctz(x);tab[i][x]=tab[i][x&(x-1)]+w[8*i+j];}
 for(int p=4;p<=6;p++)dfs(all,all,25-3*p,25-3*(13-p),B{});
 cerr<<"NODES "<<nodes<<" leaves "<<leaves<<" pure sub-bases "<<cert.size()<<"\n";for(auto a:cert){for(auto i:a)if(i>=0)cout<<i<<" ";cout<<"\n";} }
