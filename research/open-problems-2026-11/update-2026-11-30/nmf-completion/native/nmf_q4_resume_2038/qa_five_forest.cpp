#include "five_core_fast.hpp"
#include <iostream>
#include <random>
#include <stdexcept>
using namespace std;
bool slow(const int* a,int q){
 vector<int> pat;for(int j=0;j<q;j++) {
 int z=0; for(int i=0;i<5;i++)if(a[i]>>j&1)z|=1<<i;
 if(z==31)return false;if(fivecore::count(z)>=3)pat.push_back(z);}
 if(pat.size()>4)return false;sort(pat.begin(),pat.end());
 int key=0;for(int i=0;i<(int)pat.size();i++)key|=pat[i]<<(5*i);
 return binary_search(begin(FIVE_FOREST_KEYS),end(FIVE_FOREST_KEYS),key);
}
int main(){
 mt19937 rng(11282156);int count=0,pos=0;
 auto check=[&](int *a,int q){bool s=slow(a,q),f=fivecore::good(a[0],a[1],a[2],a[3],a[4]);if(s!=f)throw logic_error("fast mask");
 count++;pos+=s;};int a[5];
 for(int x=0;x<32768;x++){for(int i=0;i<5;i++)a[i]=(x>>(3*i))&7;check(a,3);}
 for(int i=0;i<180000;i++){int q=5+rng()%8;for(int j=0;j<5;j++)a[j]=rng()&((1<<q)-1);check(a,q);}
 // Independent direct five-subset search on touched/visible: the fast caller visits exactly the touched local certificates.
 int group=0;for(int i=0;i<18000;i++){int q=6+rng()%5;vector<int>N(9);for(int &t:N)t=rng()&((1<<q)-1);int v=rng()&511,u=rng()&v;
 bool won=0;for(int s=v;s;s=(s-1)&v)if(__builtin_popcount(s)==5&&(s&u)){int k=0;for(int j=0;j<9;j++)if(s>>j&1)a[k++]=N[j];if(slow(a,q)){won=1;break;}}
 if(won!=fivecore::test(N,9,v,u))throw logic_error("visible/touched mismatch");group+=won;}
 cout<<"PASS all 32768 5x3 masks and 180000 random 5xn masks, accepted "<<pos<<"; 18000 9-row touched/visible exhaustive comparisons, accepted "<<group<<"\n";
}
