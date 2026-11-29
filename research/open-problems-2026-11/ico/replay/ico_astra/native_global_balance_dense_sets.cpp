// For each choice of at most six true factor-support types, add all their
// allowable contributions and count complete native coefficient columns.
// No genuine NMF can do better with these types. The 120 cells have fixed,
// verified positive values; shared exact capacities can only improve this upper.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <cstdio>
#include <vector>
using namespace std;using U=uint32_t;using Q=uint64_t;int n,K,T[32],A[1024],best[10],sel[10],arg[10][10],I[30][4];Q tested[10];U E[1024][4];int hist[10][31];FILE*out;void dfs(int dep,int start,U a,U b,U c,U d){int ct=__builtin_popcount(a&b&c&d);tested[dep]++;hist[dep][ct]++;if(ct>=dep&&dep>=3){fprintf(out,"%d %u",dep,(a&b&c&d));for(int h=0;h<dep;h++)fprintf(out," %d",A[sel[h]]);fprintf(out,"\n");}if(ct>best[dep]){best[dep]=ct;copy(sel,sel+dep,arg[dep]);}if(dep==K)return;for(int k=start;k<n;k++){sel[dep]=k;dfs(dep+1,k+1,a|E[k][0],b|E[k][1],c|E[k][2],d|E[k][3]);}}
int main(int ac,char**av){assert(ac>=3);freopen(av[1],"r",stdin);K=atoi(av[2]);out=fopen(av[3],"w");assert(K>0&&K<9);cin>>n;for(int j=0;j<30;j++){cin>>T[j];int z=0;for(int i=0;i<12;i++)if(T[j]>>i&1)I[j][z++]=i;assert(z==4);}U V;for(int k=0;k<n;k++){cin>>A[k]>>V;for(int j=0;j<30;j++){assert(bool(V>>j&1)==((A[k]&T[j])==A[k]));if(V>>j&1)for(int u=0;u<4;u++)if(A[k]>>I[j][u]&1)E[k][u]|=1u<<j;}}dfs(0,0,0,0,0,0);for(int s=1;s<=K;s++){for(int ct=1;ct<=30;ct++)if(hist[s][ct])cout<<"h "<<s<<" "<<ct<<" "<<hist[s][ct]<<endl;cout<<"K "<<s<<" complete "<<best[s]<<" exact type subsets "<<tested[s]<<" actual source support witnesses";for(int j=0;j<s;j++)cout<<" "<<A[arg[s][j]];cout<<endl;}}
