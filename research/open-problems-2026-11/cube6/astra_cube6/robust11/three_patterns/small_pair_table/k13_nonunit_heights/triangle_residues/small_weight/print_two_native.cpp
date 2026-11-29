#include <iostream>
#include <algorithm>
#include <vector>
#include <map>
#include <set>
#include <array>
#include <cassert>
#include <cstdint>
using Z=unsigned __int128;using K=std::pair<Z,Z>;
struct X{Z v;uint64_t pair;bool operator<(X const&o)const{return v<o.v;}};int N;std::vector<Z>U;std::vector<std::vector<int>>rr;std::vector<int> z;
Z mask(std::vector<int>const&v){Z x=0;for(int s=1;s<(1<<(N-1));s++){int b=0;for(int i=0;i<N;i++)if((s>>i)&1)b+=v[i];if(b==1)x|=Z(1)<<(s-1);}return x;}
void gen(int i,int rem){if(i==N-1){z[i]=1-rem;U.push_back(mask(z));rr.push_back(z);return;}for(int a=0;a<=rem;a++){z[i]=1-a;gen(i+1,rem-a);}}
K half4(Z a,Z b,Z c,Z d){Z m=a^b;assert(m==(c^d));Z i=a&b,j=c&d;return {m|(i^j),i&j};}
int main(int argc,char**argv){for(int a=1;a<argc;a++){N=1+atoi(argv[a]);assert(N<=8&&N>=3);U.clear();rr.clear();z.assign(N,0);gen(0,N-2);int M=U.size();std::vector<X>D;D.reserve(M*(M+1)/2);std::set<K> holes,graphic,phase;
 for(int i=0;i<M;i++)for(int j=i;j<M;j++)D.push_back({U[i]^U[j],uint64_t(i)*M+j});std::sort(D.begin(),D.end());
 auto I=[&](uint64_t p){return U[p/M]&U[p%M];};auto has=[&](K g){auto i=std::lower_bound(D.begin(),D.end(),X{g.first,0});for(;i!=D.end()&&i->v==g.first;i++)if(I(i->pair)==g.second)return true;return false;};
 long long pc=0;for(int i=M;i<D.size();){assert(D[M-1].v==0);int j=i+1;while(j<D.size()&&D[j].v==D[i].v)j++;for(int k=i;k<j;k++)for(int l=k+1;l<j;l++){Z x=I(D[k].pair),y=I(D[l].pair);if(x==y)continue;pc++;K g{D[i].v|(x^y),x&y};if(!has(g))holes.insert(g);}i=j;}
 auto cut=[&](int i,int j){std::vector<int> a(N);a[i]=a[j]=1;return mask(a);};
 for(int T=0;T<1<<N;T++)if(__builtin_popcount(unsigned(T))==4){int f[4],n=0;for(int i=0;i<N;i++)if((T>>i)&1)f[n++]=i;for(int o=1;o<4;o++){int g[2],l=0;for(int j=1;j<4;j++)if(j!=o)g[l++]=f[j];graphic.insert(half4(cut(f[0],g[0]),cut(f[0],g[1]),cut(f[o],g[0]),cut(f[o],g[1])));}}
 for(int T=0;T<1<<N;T++)if(__builtin_popcount(unsigned(T))==6){for(int F=T;F;F=(F-1)&T)if(__builtin_popcount(unsigned(F))==4){int f[4],n=0;for(int i=0;i<N;i++)if((F>>i)&1)f[n++]=i;auto row=[&](int u,int v){std::vector<int>r(N);for(int i=0;i<N;i++)r[i]=((T>>i)&1)?(i==u||i==v?-1:1):0;return mask(r);};for(int o=1;o<4;o++){int g[2],l=0;for(int j=1;j<4;j++)if(j!=o)g[l++]=f[j];phase.insert(half4(row(f[0],g[0]),row(f[0],g[1]),row(f[o],g[0]),row(f[o],g[1])));}}}
 std::map<std::pair<int,bool>,int> type;for(auto g:holes){std::vector<Z>V;for(Z v:U)if(!(v&~(g.first|g.second))&&(v&g.second)==g.second)V.push_back(v&g.first);std::set<K> thirds;for(int i=0;i<V.size();i++)for(int j=i;j<V.size();j++)for(int k=j;k<V.size();k++){Z x=V[i],y=V[j],z=V[k];thirds.emplace(x^y^z,(x&y)|(x&z)|(y&z));}bool t=false;for(auto b:thirds)if(thirds.count({g.first^b.first,g.first^b.second})){t=true;break;}type[{int(V.size()),t}]++;}
 std::set<K> land=graphic;land.insert(phase.begin(),phase.end());int absent=0,extra=0;for(auto q:land)if(!holes.count(q))absent++;for(auto q:holes)if(!land.count(q))extra++;
 for(auto q:holes)if(!land.count(q)){std::cout<<"representative additional quartet:";for(int r=0;r<M;r++)if(!(U[r]&~(q.first|q.second))&&(U[r]&q.second)==q.second){std::cout<<" [";for(int v:rr[r])std::cout<<v<<',';std::cout<<']';}std::cout<<std::endl;break;}
 std::cout<<"n "<<N-1<<" true rows "<<M<<" two-pair records "<<D.size()<<" parity collisions "<<pc<<" actual doubled holes "<<holes.size()<<" four-cut "<<graphic.size()<<" six-signed "<<phase.size()<<" extras "<<extra<<" absent "<<absent<<" 3x feasibility:";for(auto&[i,c]:type)std::cout<<" (eligible="<<i.first<<" true="<<i.second<<" #"<<c<<")";std::cout<<std::endl;}}
