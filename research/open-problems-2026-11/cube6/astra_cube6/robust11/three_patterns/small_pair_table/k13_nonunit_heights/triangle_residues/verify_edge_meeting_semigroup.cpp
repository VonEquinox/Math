#include <algorithm>
#include <cassert>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
int main(){for(int n=3;n<=7;n++){int u[25],v[25],star[8]{},de[8]{},m=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){u[m]=i;v[m]=j;star[i]|=1<<m;star[j]|=1<<m++;}int len=1<<m,prev=0,phase=0;vector<unsigned char>low(len,50),count(len,0);for(int x=0;x<len;x++){int r=x^(x>>1);if(x){int w=prev^r,j=__builtin_ctz(w),delta=(r&w)?1:-1;de[u[j]]+=delta;de[v[j]]+=delta;phase^=w^star[u[j]]^star[v[j]];}prev=r;int mx=0,correct=0;for(int e=0;e<m;e++){int z=de[u[e]]+de[v[e]]-((r>>e)&1);mx=max(mx,z);correct|=(z&1)<<e;}assert(correct==phase);count[phase]++;low[phase]=min<int>(low[phase],mx);}
 map<int,int>hist;int obj=0;for(int i=0;i<len;i++){int d0=0;for(int j=0;j<n;j++)d0+=__builtin_popcount(star[j]&i)%2;assert(count[i]==(n%2?(d0?0:1<<(n-1)):1));if(count[i]){obj++;hist[low[i]]++;}}
 int peak=hist.rbegin()->first;assert(peak==(n%2?n-2:2*n-3));cout<<"PASS N "<<n<<" images "<<obj<<" sharp threshold "<<peak-1<<" certified peak-count";for(auto [h,q]:hist)cout<<" "<<h<<":"<<q;cout<<endl;}return 0;}
