#include <bits/stdc++.h>
using namespace std;using u32=uint32_t;using u64=uint64_t;int pc(unsigned v){return __builtin_popcount(v);}int lb(unsigned v){return __builtin_ctz(v);}
const int N=840,L=11,W=14;u32 z[32],A[L],B[L];int E[32][30],ev[N][2],cov[N],miss,con,kc,hit[L];u64 bad[N][W],priv[L][W];vector<array<u32,L>> seeds;std::mt19937 rng;
u32 rows(u32 b){u32 a=0;for(int i=0;i<32;i++)if(!(z[i]&b))a|=u32(1)<<i;return a;}
u32 cols(u32 a){u32 b=(1u<<30)-1;while(a){int i=lb(a);a&=a-1;b&=~z[i];}return b;}
int conflicts(int l,int e){u64 s=0;for(int j=0;j<W;j++)s+=__builtin_popcountll(bad[e][j]&priv[l][j]);return int(s);}
void flip(int i,int j,int l){int e=E[i][j];int o=cov[e];int bit=1<<l,n=o^bit;
 if(o==0)--miss;else if(!(o&(o-1))){int t=lb(o);priv[t][e>>6]^=1ull<<(e%64);con-=conflicts(t,e);--hit[t];}
 if(n==0)++miss;else if(!(n&(n-1))){int t=lb(n);con+=conflicts(t,e);++hit[t];priv[t][e>>6]^=1ull<<(e%64);}
 cov[e]=n;
}
void change(int l,u32 a,u32 b){u32 u=A[l]^a,v=A[l]&a;while(u){int i=lb(u);u&=u-1;u32 h=(a>>i&1)?b:B[l];while(h){int j=lb(h);h&=h-1;flip(i,j,l);}}while(v){int i=lb(v);v&=v-1;u32 h=B[l]^b;while(h){int j=lb(h);h&=h-1;flip(i,j,l);}}A[l]=a;B[l]=b;}
void init(const array<u32,L>&q){memset(cov,0,sizeof(cov));memset(priv,0,sizeof(priv));memset(hit,0,sizeof(hit));memset(A,0,sizeof(A));memset(B,0,sizeof(B));miss=N;con=0;for(int l=0;l<L;l++){u32 a=rows(q[l]);change(l,a,cols(a));}}
int main(int argc,char**argv){rng.seed(atoi(argv[2])); string file=argv[1], out=argv[3];ifstream f(file);for(auto&x:z)f>>x;int n,np,ns;f>>n>>np>>ns;assert(n==N);for(int e=0;e<N;e++){int i,j;f>>i>>j;ev[e][0]=i;ev[e][1]=j;E[i][j]=e;}for(int v=0;v<np;v++){int a,b;f>>a>>b;bad[a][b>>6]|=1ull<<(b%64);bad[b][a>>6]|=1ull<<(a%64);}for(int i=0;i<ns;i++){array<u32,L>s;for(auto&b:s)f>>b;seeds.push_back(s);}int BM=N,BC=INT_MAX,BN=INT_MAX;array<u32,L>best;int steps=0;
 for(int i=0;i<ns;i++){init(seeds[i]);cout<<"initial "<<i<<" "<<miss<<" "<<con<<endl;}
 std::uniform_real_distribution<double> ur(0,1);int round=0;auto start=chrono::steady_clock::now();
 while(chrono::duration<double>(chrono::steady_clock::now()-start).count()<atof(argv[4])){++round;array<u32,L>s;if(round%4==0&&BM<N)s=best;else if(round%4<=2)s=seeds[rng()%ns];else for(auto &b:s){b=0;while(pc(b)<int(5+rng()%8))b|=1u<<(rng()%30);}init(s);
 int terms=round%4==3?0:1;int wmiss=terms?int(4+rng()%45):1;int roundsz=15000;double T0=(terms?12.0:2.1)*(1+.7*ur(rng)),T1=terms?.18:.07;double rat=pow(T1/T0,1./roundsz),T=T0;
 for(int ii=0;ii<roundsz;++ii,T*=rat){steps++;int l=rng()%L;u32 oa=A[l],ob=B[l],a=oa,b=ob;int am=miss,ac=con;bool side=(rng()&1);if(side){int i=rng()%32;a^=u32(1)<<i;b=cols(a);a=rows(b);}else{int j=rng()%30;b^=u32(1)<<j;a=rows(b);b=cols(a);}if(a==oa)continue;change(l,a,b);
  if(miss<BM ||(miss==BM&&con<BC)){BM=miss;BC=con;copy(B,B+L,best.begin());cout<<"best "<<miss<<" "<<con<<" steps "<<steps<<" in "<<round<<endl;ofstream w(out+".best");w<<miss<<" "<<con<<endl;for(int l=0;l<L;l++)w<<A[l]<<" "<<B[l]<<endl;}
  if(miss+con<BN){BN=miss+con;ofstream w(out+".fewer");w<<miss<<" "<<con<<endl;for(int l=0;l<L;l++)w<<A[l]<<" "<<B[l]<<endl;}
  if(!miss&& !con)return 0;int d=wmiss*(miss-am)+terms*(con-ac);if(d>0 && ur(rng)>=exp(-d/T))change(l,oa,ob);
 }
 }cout<<"done "<<steps<<" "<<BM<<" "<<BC<<endl;
}
