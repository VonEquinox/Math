namespace PortHall{
using u64=uint64_t;u64 levels[40],edgeTrips[21],Duse[7][64];int spoke[7][6],maxr=0;long long tried=0,ok=0;bool prepared=false;
void init(){if(prepared)return;prepared=true;for(int i=0;i<7;i++){int l=0;for(int j=0;j<7;j++)if(i!=j)spoke[i][l++]=ep[i][j];for(int m=0;m<64;m++){unsigned B=0;for(int k=0;k<6;k++)if(m>>k&1)B|=1u<<spoke[i][k];for(auto&p:dv[i])if(!(p.price.y&~B))Duse[i][m]|=1ULL<<p.t;}}for(int t=0;t<35;t++)for(int e:te[t])edgeTrips[e]|=1ULL<<t;}
void set(){init();std::fill(levels,levels+40,0);maxr=0;for(int t=0;t<35;t++){assert(rem[t]<40);maxr=max(maxr,rem[t]);for(int j=0;j<rem[t];j++)levels[j]|=1ULL<<t;}}
void change(int t,int n,int delta){if(delta>0)levels[n-1]|=1ULL<<t;else levels[n]&=~(1ULL<<t);}
int wt(u64 mask){int n=0;for(int j=0;j<maxr;j++)n+=__builtin_popcountll(levels[j]&mask);return n;}
bool test(unsigned B,int depth,int ec){tried++;int nt=0;u64 sup[8];int need[8];I7 u{};for(int d=depth;d<(int)dqueue.size();d++)u[dqueue[d]]++;
 for(int i=0;i<7;i++)if(u[i]){int m=0;for(int j=0;j<6;j++)m|=((B>>spoke[i][j])&1)<<j;u64 z=Duse[i][m];if(wt(z)<u[i])return false;sup[nt]=z;need[nt++]=u[i];}
 if(ec){u64 z=0;for(unsigned q=B;q;q&=q-1)z|=edgeTrips[__builtin_ctz(q)];if(wt(z)<ec)return false;sup[nt]=z;need[nt++]=ec;}
 u64 uni[256];int sz[256];uni[0]=0;sz[0]=0;for(int m=1;m<(1<<nt);m++){int bit=__builtin_ctz((unsigned)m),q=m&(m-1);uni[m]=uni[q]|sup[bit];sz[m]=sz[q]+need[bit];if(q&&wt(uni[m])<sz[m])return false;}ok++;return true;}
}
