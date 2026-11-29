// Integer bounded-memory certificate proposer for rank-one support-only cone quotas.
// Fictitious play may fail to find a valid score; such a case remains OPEN. A success includes the entire sparse dual.
#include <cstdio>
#include <vector>
#include <algorithm>
#include <cassert>
#include <cstdint>
using namespace std;using M=uint32_t;using VI=vector<int>;int main(int ac,char**av){int lim=atoi(av[1]),n;scanf("%d",&n);VI I(n),J(n);for(int i=0;i<n;i++)scanf("%d%d",&I[i],&J[i]);uint32_t seed=379;auto rnd=[&](){return seed^=seed<<13,seed^=seed>>17,seed^=seed<<5,seed;};
 int m;while(scanf("%d",&m)==1){vector<VI>row(m),col(n);VI z(m),v(n),w(n);for(int r=0;r<m;r++){M a,b;scanf("%u%u",&a,&b);for(int i=0;i<n;i++)if((a>>I[i]&1)&&(b>>J[i]&1))row[r].push_back(i),col[i].push_back(r);}int sc=0,step=0;for(int k=1;k<=lim;k++){int ix=rnd()%n,mn=v[ix];for(int i=0;i<n;i++)if(v[i]<mn)mn=v[ix=i];w[ix]++;for(int r:col[ix])z[r]++;
 int id=rnd()%m;sc=z[id];for(int i=0;i<m;i++)if(z[i]>sc)sc=z[id=i];if(k>10*sc){step=k;break;}for(int i:row[id])v[i]++;}
 if(!step)printf("OPEN\n");else{int t=0;for(int a:w)t+=a>0;printf("OK %d %d %d",step,sc,t);for(int i=0;i<n;i++)if(w[i])printf(" %d %d",i,w[i]);printf("\n");}fflush(stdout);}}
