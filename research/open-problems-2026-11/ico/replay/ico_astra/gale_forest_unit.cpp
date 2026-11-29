#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;using M=uint64_t;M bit(int i){return 1ull<<i;}int sz(M u){return __builtin_popcountll(u);}
int n,nof,scaleQ=8192,chosen[40],c[64];string typeNow="unit";int lowerQ[1024][11],loadQ[1024];
bool putQ(int h,int k,int y){if(lowerQ[h][k]>=y)return true;loadQ[h]+=y-lowerQ[h][k];lowerQ[h][k]=y;return loadQ[h]<=scaleQ;}
#include "gale_forest.hpp"
int main(){int nt;cin>>nt;fill(chosen,chosen+40,-1);int yes=0,no=0;while(nt--){int expect,m;cin>>n>>expect>>m;nof=(n==30?32:30);apRead();apReset();memset(lowerQ,0,sizeof(lowerQ));memset(loadQ,0,sizeof(loadQ));bool ok=true;for(int i=0;i<m;i++){int a,b,k;cin>>a>>b>>k;if(ok)ok=apEdge(a,b,k)&&putQ(a*n+b,k,scaleQ);}assert(ok==expect);if(ok)yes++;else no++;apUndo(0);for(int k=0;k<11;k++)for(int j=0;j<n+nof;j++)assert(parP[k][j]==j&&memP[k][j]==bit(j)&&pt[k][j]==EX{});}
 cout<<"exact original and transpose: "<<yes<<" true positive repeated controls, "<<no<<" cycle-holonomy rejections. All forest rollback parents, potentials and component masks restored. Distinct target-ratio triples "<<apCache.size()<<", across-merge quotas "<<pathForce<<"."<<endl;}
