// Directly test ALL C(30,10) physical support masks; compare member-by-member to the disjoint target H3 orbit expansion of the supplied 169,640 representatives.
// Input: signed target group + exact projective-coloop truth table independently derived by 5x5 modular rank with minor bound <101.
#include <bits/stdc++.h>
using namespace std;using U=uint32_t;int ch[31][11],gr[120][30],ix[30],sd[30],co[32768];U lo[32768],hi[32768];
int index10(U t){int j=0,s=0;for(;t;t&=t-1)s+=ch[__builtin_ctz(t)][++j];assert(j==10);return s;}
int main(int ac,char**av){assert(ac==4);for(int r=0;r<=30;r++){ch[r][0]=1;for(int c=1;c<=10;c++)ch[r][c]=r?ch[r-1][c]+ch[r-1][c-1]:0;}assert(ch[30][10]==30045015);ifstream st(av[1]);for(int a=0;a<15;a++)for(int k=0;k<2;k++){int v;st>>v;sd[v]=k;ix[v]=a;}for(int&a:co)st>>a;assert(st);
 for(int t=1;t<32768;t++){int j=__builtin_ctz(t),h=t^(1<<j);lo[t]=lo[h]|1u<<(ix[j]+15*sd[j]);j+=15;hi[t]=hi[h]|1u<<(ix[j]+15*sd[j]);}
 ifstream gf(av[2]);set<array<int,30>>S;for(auto&g:gr){array<int,30>p;for(int i=0;i<30;i++){gf>>g[i];p[i]=g[i];}assert(S.insert(p).second);sort(p.begin(),p.end());for(int j=0;j<30;j++)assert(p[j]==j);}assert(gf);
 ifstream rep(av[3]);int mult,r,v,a[10];vector<uint8_t>covers(ch[30][10]);uint64_t weighted=0,orbits=0;
 while(rep>>mult>>r){for(int&i:a)rep>>i;set<U>orb;for(auto&g:gr){U t=0;for(int i:a)t|=1u<<g[i];orb.insert(t);}assert((int)orb.size()==mult);for(U t:orb){int w=index10(t);assert(!covers[w]);covers[w]=1;}weighted+=mult;orbits++;}assert(weighted==20228175&&orbits==169640);
 U t=1023,lim=1u<<30;int j=0,cy=0,coo=0;for(;t<lim;j++){U pair=lo[t&32767]|hi[t>>15],A=pair&32767,B=pair>>15,seen=A|B,cyc=(A&B)|co[seen];bool ok=cyc==seen;assert(index10(t)==j&&ok==bool(covers[j]));cy+=ok;coo+=!ok;U s=t&-t,u=t+s;t=u|(((u^t)>>2)/s);}
 assert(j==30045015&&cy==20228175&&coo==9816840);cout<<"PASS direct 30-choose-10 = "<<j<<" individually tested; cyclic "<<cy<<" exactly and only in the "<<orbits<<" disjoint listed H3 orbits; all other "<<coo<<" have a physical coloop and cannot be the complete nonzero residual support. No orbit count alone is used."<<endl;}
