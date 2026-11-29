/* Exact last N=8,L=1 branch. Analysis in THIN_TRIPLE_N9_ZH.md; no external catalog. Normal scale6. */
#include <array>
#include <vector>
#include <algorithm>
#include <iostream>
#include <set>
#include <map>
#include <cassert>
using namespace std;using W=array<int,8>;using Mat=array<W,8>;
int dp(W const&a,W const&b){int s=0;for(int j=0;j<8;j++)s+=a[j]*b[j];return s;}
vector<W> Q,R;vector<W> S;map<int,long long>n5,n6;long long seen=0,pass=0,ok=0,gram=0;
int first(W const&a){return a[0];}
bool comp(W const&x,W const&y){int k=dp(x,y);return 1LL*k*k<=1LL*(144-dp(x,x))*(144-dp(y,y));}
bool root(W const&hh){int z=0;for(int i=0;i<8;i++)z+=hh[i]==6;return z==2;}
long long det3(Mat const&G,int i,int j,int k,int a,int b,int c){return (long long)G[i][a]*(G[j][b]*G[k][c]-G[j][c]*G[k][b])+(long long)G[i][b]*(G[j][c]*G[k][a]-G[j][a]*G[k][c])+(long long)G[i][c]*(G[j][a]*G[k][b]-G[j][b]*G[k][a]);}
void test(){seen++;W v;for(int j=0;j<8;j++){v[j]=12;int w=0;for(auto&r:S){v[j]-=r[j];w+=r[j]==6;}w+=v[j]==6;if(w!=(j==0?2:3))return;}if(!root(v)||dp(v,v)>144)return;for(auto&r:S)if(!comp(r,v))return;pass++;S.push_back(v);Mat G={};for(int i=0;i<8;i++)for(int j=0;j<8;j++){G[i][j]=(i==j?144:0);for(auto const&r:S)G[i][j]-=r[i]*r[j];}for(int i=0;i<8;i++){if(G[i][i]<0){S.pop_back();return;}for(int j=0;j<i;j++)if(G[i][i]*G[j][j]<G[i][j]*G[i][j]){S.pop_back();return;}}
for(int i=0;i<8;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)for(int a=0;a<8;a++)for(int b=0;b<a;b++)for(int c=0;c<b;c++)if(det3(G,i,j,k,a,b,c)){S.pop_back();return;}gram++;
for(int s=1;s<255;s++){int h=0,b=0;for(auto const&r:S){int u=0;for(int i=0;i<8;i++)if(s>>i&1)u+=r[i];h+=u==6;}if(h<2){S.pop_back();return;}if(h==2){for(int i=0;i<8;i++)if(s>>i&1)for(int j=0;j<8;j++)if(s>>j&1)b+=G[i][j];if(b!=72){S.pop_back();return;}}}ok++;if(ok<4){cout<<"POSSIBLE"<<endl;for(auto r:S){for(int x:r)cout<<x<<' ';cout<<endl;}}S.pop_back();}
void more(int need,int start){if(!need){test();return;}for(int i=start;i<R.size();i++){bool yes=true;for(auto&r:S)if(!comp(r,R[i])){yes=false;break;}if(!yes)continue;S.push_back(R[i]);more(need-1,i+1);S.pop_back();}}
void go(int nx,int lim){auto&st=lim==5?n5:n6;st[S.size()]++;if(S.size()==lim){more(7-lim,0);return;}for(int i=nx;i<Q.size();i++){bool yes=true;for(auto&r:S)if(!comp(r,Q[i])){yes=false;break;}if(!yes)continue;S.push_back(Q[i]);go(i+1,lim);S.pop_back();}}
int main(){W D={0,-3,-3,-3,3,6,6,6},C={-2,-2,-2,-2,2,6,6,6};for(auto v:{D,C}){sort(v.begin(),v.end());do{if(v[0]==0)Q.push_back(v);if(v[0]==6)R.push_back(v);}while(next_permutation(v.begin(),v.end()));}assert(Q.size()==140);S.push_back(Q[0]);for(int k:{5,6})go(1,k);cout<<"zero-light D 140; light-one D+/3 A2 pool "<<R.size()<<" stages5 ";for(auto z:n5)cout<<z.first<<':'<<z.second<<' ';cout<<"stages6 ";for(auto z:n6)cout<<z.first<<':'<<z.second<<' ';cout<<" 7 dominant placements "<<seen<<" candidate last rows "<<pass<<" Gram rank<=2 "<<gram<<" original-cover+all-tight-norm "<<ok<<endl;return ok?7:0;}
