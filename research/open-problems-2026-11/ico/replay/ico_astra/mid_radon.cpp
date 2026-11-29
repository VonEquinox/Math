// A rigorous affine-independence test even with optional memberships and contested ownership.
#include <cstdio>
#include <vector>
#include <algorithm>
#include <cassert>
using namespace std;int main(){int r;while(scanf("%d",&r)==1){int S=1<<r;int avail[16]={},cl[2048]={};vector<int>groups[16];for(int i=0;i<r;i++){int f;scanf("%d%d",&avail[i],&f);for(int j=0;j<f;j++){int u;scanf("%d",&u);groups[i].push_back(u);}}
 for(int m=0;m<2048;m++){for(int i=0;i<r;i++){bool possible=true;for(int q:groups[i])if(!(q&m)){possible=false;break;}if(possible)cl[m]|=(1<<i);}}
 vector<int>uq(S),closure(S);vector<char>ok(S);ok[0]=1;int maxn=0, example=0;
 for(int w=1;w<S;w++){int b=w&-w,i=__builtin_ctz(b);uq[w]=uq[w^b]|avail[i];closure[w]=cl[uq[w]];if(b==w){ok[w]=1;continue;}
  bool ready=true;for(int t=w;t;t&=t-1){int a=t&-t;if(!ok[w^a]){ready=false;break;}} if(!ready)continue;
  for(int l=(w-1)&w;l;l=(l-1)&w){if(!(l&b))continue;int p=w^l;if((p&~closure[l])==0 && (l&~closure[p])==0){ready=false;break;}}
  if(!ready)continue;ok[w]=1;int h=__builtin_popcount((unsigned)w);if(h>maxn){maxn=h;example=w;}
 }
 printf("%d %d\n",maxn,example);fflush(stdout);
}}
