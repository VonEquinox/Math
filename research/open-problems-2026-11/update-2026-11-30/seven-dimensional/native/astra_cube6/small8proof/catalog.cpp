#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using P=array<int,7>;int pc(U a){return __builtin_popcountll(a);}
int main(){vector<int>v;for(int x=1;x<128;x++)if(pc(x)<=3)v.push_back(x);ifstream f("classes.txt");int d,w;P a;vector<U>all;ofstream bin("nonedge.bin",ios::binary);
 while(f>>d>>w){for(int&x:a)f>>x;do{U m=0;for(int i=0;i<63;i++){int z=0;for(int j=0;j<7;j++)if((v[i]>>j)&1)z+=a[j];if(z==d)m|=1ull<<i;}all.push_back(m);if(pc(m)!=32)bin.write((char*)&m,8);}while(next_permutation(a.begin(),a.end()));}
 sort(all.begin(),all.end());assert(all.size()==223559&&unique(all.begin(),all.end())==all.end());cout<<"six-dimensional real maximal supports "<<all.size()<<", non-cut supports "<<count_if(all.begin(),all.end(),[](U m){return pc(m)!=32;})<<endl;return 0;}
