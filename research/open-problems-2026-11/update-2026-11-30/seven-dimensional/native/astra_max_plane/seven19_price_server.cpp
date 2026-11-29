// Mapped exact native pricing, bounded working memory. Interactively calculate integral slopes, retain/search slots, report max-scoring labels for heuristic LP column generation.
#define main price_utility_unused
#include "seven_priced_columns.cpp"
#undef main
#include<sys/mman.h>
#include<sys/stat.h>
#include<fcntl.h>
#include<unistd.h>
int main(int ac,char**av){int fd=open(av[1],O_RDONLY);assert(fd>=0);struct stat st;fstat(fd,&st);size_t nn=st.st_size/sizeof(Col);assert(st.st_size%sizeof(Col)==0);auto *C=(Col*)mmap(nullptr,st.st_size,PROT_READ,MAP_SHARED,fd,0);assert(C!=MAP_FAILED);for(int s=1;s<128;s++){int u=__builtin_popcount((unsigned)s);layers[min(u,8-u)-1][s>>6]|=U(1)<<(s%64);}vector<int>act;int k=0,m=0,t=0,rho[128]{},lb=0;ios::sync_with_stdio(false);cin.tie(nullptr);char op;while(cin>>op){
 if(op=='G'){int g;cin>>g>>k>>m;int p=__builtin_popcount((unsigned)g);t=m-p;U positive[2]{};int sw=0;for(int s=1;s<128;s++){int ix=0,c=0;for(int a=0;a<8;a++)for(int b=a+1;b<8;b++,ix++)if(g>>ix&1)c+=(s>>a^s>>b)&1;rho[s]=max(0,k-c);if(rho[s])positive[s>>6]|=U(1)<<(s%64);int z=__builtin_popcount((unsigned)s);sw+=wt[min(z,8-z)-1]*rho[s];}lb=sw-(t-1)*5040;act.clear();for(int i=0;i<nn;i++){auto&c=C[i];if(c.cost<lb)continue;U a=c.w[0]&positive[0],b=c.w[1]&positive[1];int cost=0;for(int h=0;h<4;h++)cost+=wt[h]*(__builtin_popcountll(a&layers[h][0])+__builtin_popcountll(b&layers[h][1]));if(cost>=lb)act.push_back(i);}cout<<lb<<' '<<act.size()<<endl;}
 else if(op=='F'){int k;cin>>k;vector<array<U,2>>cond(k);for(auto&v:cond)cin>>v[0]>>v[1];int z=0;for(int j:act){auto&r=C[j];bool b=true;for(auto&v:cond)if(!(r.w[0]&v[0])&&!(r.w[1]&v[1])){b=false;break;}if(b)act[z++]=j;}act.resize(z);cout<<z<<endl;}
 else if(op=='R'){int n,seed;cin>>n>>seed;mt19937 rng(seed);if(act.size()<=n){for(int i:act)cout<<i<<' ';}else{for(int i=0;i<n;i++)cout<<act[rng()%act.size()]<<' ';}cout<<endl;}
 else if(op=='I'){cout<<act.size()<<' ';for(int i:act)cout<<i<<' ';cout<<endl;}
 else if(op=='D'||op=='P'){int y[128]{},top;cin>>top;I need=0,hs=0;for(int s=1;s<128;s++){cin>>y[s];hs+=y[s];need+=I(rho[s])*y[s];}assert(hs<(1ll<<30));int lut[16][256]{};for(int i=0;i<16;i++)for(int b=1;b<256;b++)lut[i][b]=lut[i][b&(b-1)]+y[i*8+__builtin_ctz((unsigned)b)];vector<int>sc(act.size());int M=0;for(int i=0;i<act.size();i++){auto*b=(const unsigned char*)&C[act[i]];int h=0;for(int j=0;j<16;j++)h+=lut[j][b[j]];sc[i]=h;M=max(M,h);}cout<<M<<' '<<need<<' ';
 if(op=='D'){if(need>I(t)*M){act.clear();cout<<0<<endl;continue;}const I th=need-I(t-1)*M;int n=0;for(int i=0;i<act.size();i++)if(sc[i]>=th)act[n++]=act[i];act.resize(n);cout<<n<<endl;}
 else{int n=min<int>(top,act.size());if(n==0){cout<<0<<endl;continue;}vector<int>sh(sc);nth_element(sh.begin(),sh.begin()+n-1,sh.end(),greater<int>());int th=sh[n-1];cout<<n;for(int i=0;i<act.size();i++)if(sc[i]>th){cout<<' '<<act[i];n--;}for(int i=0;n>0&&i<act.size();i++)if(sc[i]==th){cout<<' '<<act[i];n--;}cout<<endl;}}
 }
 return 0;}
