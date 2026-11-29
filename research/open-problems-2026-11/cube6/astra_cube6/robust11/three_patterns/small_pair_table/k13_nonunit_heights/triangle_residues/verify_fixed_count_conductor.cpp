#include <algorithm>
#include <cassert>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
int main(){for(int n=3;n<=7;n++){int u[25],v[25],star[8]{},de[8]{},m=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){u[m]=i;v[m]=j;star[i]|=1<<m;star[j]|=1<<m++;}int len=1<<m,prev=0,phase=0;vector<unsigned char>low(len,50),lowm(len,70),count(len,0);for(int x=0;x<len;x++){int r=x^(x>>1);if(x){int w=prev^r,j=__builtin_ctz(w),delta=(r&w)?1:-1;de[u[j]]+=delta;de[v[j]]+=delta;phase^=w^star[u[j]]^star[v[j]];}prev=r;int mx=0,correct=0;for(int e=0;e<m;e++){int z=de[u[e]]+de[v[e]]-((r>>e)&1);mx=max(mx,z);correct|=(z&1)<<e;}assert(correct==phase);count[phase]++;low[phase]=min<int>(low[phase],mx);lowm[phase]=min<int>(lowm[phase],__builtin_popcount(r));}
 map<int,int>hist,cs;int max0[2]={},obj=0;for(int i=0;i<len;i++){int d0=0;for(int j=0;j<n;j++)d0+=__builtin_popcount(star[j]&i)%2;assert(count[i]==(n%2?(d0?0:1<<(n-1)):1));if(count[i]){obj++;hist[low[i]]++;cs[lowm[i]]++;max0[__builtin_popcount(i)%2]=max<int>(max0[__builtin_popcount(i)%2],lowm[i]);}}
 int L=n%2?((n-1)*(n-1)/4):m;for(int t=0;t<2;t++)assert(max0[t]==L-((L-t)%2));cout<<"fixed-count by edge parity N "<<n<<" even/odd maxima "<<max0[0]<<"/"<<max0[1]<<" count_by_min_edges";for(auto [j,h]:cs)cout<<" "<<j<<":"<<h;cout<<endl;int peak=hist.rbegin()->first;assert(peak==(n%2?n-2:2*n-3));cout<<"PASS N "<<n<<" images "<<obj<<" sharp threshold "<<peak-1<<" certified peak-count";for(auto [h,q]:hist)cout<<" "<<h<<":"<<q;cout<<endl;}return 0;}
