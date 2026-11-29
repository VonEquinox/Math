#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <vector>
using namespace std; using B=uint32_t;
array<B,3> T[30][30][30];
int main(){
 int a,b,c;B p,q,r;int n=0;while(cin>>a>>b>>c>>p>>q>>r){T[a][b][c]={p,q,r};++n;}assert(n==4060);
 long all=0,v0=0,v1=0;
 for(int a=29;a>=7;--a)for(int b=a-1;b>=6;--b)for(int c=b-1;c>=5;--c)for(int d=c-1;d>=4;--d)for(int e=d-1;e>=3;--e)for(int f=e-1;f>=2;--f)for(int g=f-1;g>=1;--g)for(int h=g-1;h>=0;--h){
  ++all;int vs[8]={h,g,f,e,d,c,b,a};B S=0;for(int i:vs)S|=1u<<i;
  if((T[h][g][f][2]&S)==S){++v0;cout<<S<<" 0\n";continue;}
  array<B,6> F{};int z=0;
  for(int i=7;i>1&&z<=6;--i)for(int j=i-1;j>0&&z<=6;--j)for(int k=j-1;k>=0&&z<=6;--k){
   auto [p,q,r]=T[vs[k]][vs[j]][vs[i]];
   if((p&S)&&(q&S))continue;
   B r0=r&S;int l=0;while(l<z&&F[l]!=r0)++l;
   if(l==z){if(z<6)F[z]=r0;++z;}
  }
  if(z>6)continue;assert(z==6);++v1;cout<<S<<" "<<z;for(B x:F)cout<<" "<<x;cout<<"\n";
 }
 assert(all==5852925&&v0==270&&v1==1335);
 cerr<<"independent all physical 8 sets "<<all<<" planar "<<v0<<" and ≤6 facets "<<v1<<"\n";
}
