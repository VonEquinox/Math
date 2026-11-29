// Exact and exhaustive C(30,11) support ledger for the genuine AU failure set,
// partitioned by number of antipodal native pairs. Cyclicity here is NECESSARY only.
// All symmetry is geometric symmetry of the target, not the unknown rank-one labels.
#include <cstdio>
#include <vector>
#include <set>
#include <array>
#include <algorithm>
#include <cstdint>
#include <cassert>
using namespace std;using M=uint32_t;int ch[31][12],co[32768],side[30],ix[30],g[120][30];M code[2][32768],perm[120][2][32768];int pc(M x){return __builtin_popcount(x);}int indexof(M v){int j=0,s=0;for(;v;v&=v-1)s+=ch[__builtin_ctz(v)][++j];return s;}
int main(int ac,char**av){assert(ac==4);FILE*fr=fopen(av[1],"r"),*gr=fopen(av[2],"r"),*log=fopen(av[3],"w");assert(fr&&gr&&log);for(int j=0;j<15;j++)for(int s=0;s<2;s++){int a;assert(fscanf(fr,"%d",&a)==1);ix[a]=j;side[a]=s;}for(int&v:co)assert(fscanf(fr,"%d",&v)==1);for(auto&u:g){for(int&v:u)assert(fscanf(gr,"%d",&v)==1);}for(int n=0;n<=30;n++){ch[n][0]=1;for(int j=1;j<=11;j++)ch[n][j]=n?ch[n-1][j]+ch[n-1][j-1]:0;}assert(ch[30][11]==54627300);
 for(int s=0;s<2;s++)for(M m=1;m<32768;m++){int v=__builtin_ctz(m)+15*s;M rest=m&(m-1);code[s][m]=code[s][rest]|(1u<<(ix[v]+15*side[v]));for(int k=0;k<120;k++)perm[k][s][m]=perm[k][s][rest]|(1u<<g[k][v]);}
 vector<unsigned char>marked(ch[30][11]);int tot[6]={},cyc[6]={},no[6]={},yes[6]={};M m=(1u<<11)-1;int idx=0;while(m<(1u<<30)){M u=code[0][m&32767]|code[1][m>>15],a=u&32767,b=u>>15,k=pc(a&b);bool ok=(((a&b)|co[a|b])==(a|b));assert(k<=5);tot[k]++;cyc[k]+=ok;
 if(!marked[idx]){set<M>R;for(int i=0;i<120;i++)R.insert(perm[i][0][m&32767]|perm[i][1][m>>15]);assert(*R.begin()==m);for(M y:R){int j=indexof(y);assert(!marked[j]);marked[j]=1;}if(ok){yes[k]++;fprintf(log,"%u %d %d\n",m,k,(int)R.size());}else no[k]++;}
 idx++;M z=m&-m,t=m+z;m=t|(((m^t)>>2)/z);}
 assert(idx==ch[30][11]);for(auto v:marked)assert(v);fclose(log);for(int i=0;i<=5;i++)printf("PAIRS %d literal %d cyclic %d good-orbits %d bad-orbits %d\n",i,tot[i],cyc[i],yes[i],no[i]);printf("PASS each of %d literal physical eleven-sets tested, all disjoint orbit maps and signed stress coloops. These are candidate supports, not proof of width eleven.\n",idx);}
