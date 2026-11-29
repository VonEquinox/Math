// Independent true target-first graph enumeration. Source row/column names use restricted-growth strings at their first marked target, so unmarked true positive-height sources remain available in the tail. Does not enumerate masks modulo permutations, unlike native_graph_k5_leftcore_allslots.cpp.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;static uint8_t pos[4096][4096];int A,B,K,mask,Q[12],xs[12],grid[5][7],r[5],c[7],ee[12],ff[12];long long calls,sets;
inline bool cell(int i,int j){return grid[i][j]>=0;}inline int bit(int i,int j){return 1<<grid[i][j];}
void go(int t,int nr,int nc){calls++;if(t==K){sets++;cout<<mask<<" assignment "<<A<<" "<<B;for(int i=0;i<A;i++)for(int j=0;j<B;j++)cout<<" "<<grid[i][j];cout<<"\n";return;}int z=xs[t],s=Q[z];for(int i=0;i<min(A,nr+1);i++)for(int j=0;j<min(B,nc+1);j++){if(cell(i,j))continue;int a=r[i],b=c[j];r[i]&=s;c[j]&=s;bool ok=r[i]&&c[j]&&!(s&~(r[i]|c[j]));for(int h=0;ok&&h<t;h++)if(ee[h]==i||ff[h]==j)ok=!(Q[xs[h]]&~(r[ee[h]]|c[ff[h]]));for(int i1=0;ok&&i1<nr;i1++)if(i1!=i&&cell(i1,j))for(int j1=0;ok&&j1<nc;j1++)if(j1!=j&&cell(i,j1)){
 if(cell(i1,j1))ok=pos[(1<<z)|bit(i1,j1)][bit(i,j1)|bit(i1,j)];
 for(int i2=0;ok&&i2<nr;i2++)if(i2!=i&&i2!=i1&&cell(i2,j1))for(int j2=0;ok&&j2<nc;j2++)if(j2!=j&&j2!=j1&&cell(i2,j2)&&cell(i1,j2))ok=pos[(1<<z)|bit(i2,j1)|bit(i1,j2)][bit(i,j1)|bit(i2,j2)|bit(i1,j)];}
 if(ok){grid[i][j]=z;ee[t]=i;ff[t]=j;go(t+1,max(nr,i+1),max(nc,j+1));grid[i][j]=-1;}r[i]=a;c[j]=b;}}
int main(int ac,char**v){assert(ac==6);ifstream p(v[1]);int a,b;while(p>>a>>b)pos[a][b]=1;ifstream in(v[2]);for(int i=0;i<36;i++)in>>a;for(int&i:Q)in>>i;assert(in);A=atoi(v[3]);B=atoi(v[4]);mask=atoi(v[5]);K=0;for(int i=0;i<12;i++)if(mask>>i&1)xs[K++]=i;assert(K<=12);for(auto&x:grid)for(int&j:x)j=-1;fill(r,r+5,1023);fill(c,c+7,1023);go(0,0,0);cerr<<"cold genuine graph target-first "<<A<<" "<<B<<" "<<mask<<" rows "<<sets<<" calls "<<calls<<endl;}
