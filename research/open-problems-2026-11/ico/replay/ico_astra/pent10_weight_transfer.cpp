#include <cstdio>
#include <vector>
#include <cstdint>
using namespace std;struct W{int i,j,q;};int main(){int n;scanf("%d",&n);vector<vector<W>>W0(n);vector<long long>budget(n);for(int a=0,m;a<n;a++){scanf("%d",&m);W0[a].resize(m);long long s=0;for(auto& w:W0[a]){scanf("%d %d %d",&w.i,&w.j,&w.q);s+=w.q;}budget[a]=(s-1)/10;}
 int k;while(scanf("%d",&k)==1){vector<pair<unsigned,unsigned>>Y(k);for(auto&v:Y)scanf("%u %u",&v.first,&v.second);int win=-1;for(int a=0;a<n;a++){bool ok=1;for(auto[r,c]:Y){long long s=0;for(auto[i,j,x]:W0[a])if((r>>i&1)&&(c>>j&1))s+=x;if(s>budget[a]){ok=0;break;}}if(ok){win=a;break;}}printf("%d\n",win);fflush(stdout);}}
