// Exact integral orbit-aggregate maximum for genuine 7D residual columns: enumerate all primitive sorted coefficient representatives of actual noncut maximal hyperplanes and the necessary common-end wedge. Never require an entire configuration to be symmetric.
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <array>
#include <algorithm>
#include <set>
#include <cassert>
using namespace std;using U=uint64_t;using A=array<int,8>;using B=array<U,2>;int main(int n,char**v){ifstream f(v[1]);int no,na,nf,nt;f>>no>>na>>nf>>nt;array<int,128>ob{};for(int j=1;j<128;j++)f>>ob[j];vector<A>P(na);for(auto&a:P)for(int&i:a)f>>i;vector<B>F(nf);for(auto&a:F)f>>a[0]>>a[1];set<string>out;unsigned long long uniq=0,reps=0,allowed=0;
 for(int t=0;t<nt;t++){int d;A a;f>>d;for(int&i:a)f>>i;do{uniq++;bool ok=1;for(auto&p:P){for(int i=0;i<8;i++){int b=a[p[i]];if(a[i]==b)continue;if(b<a[i])ok=0;break;}if(!ok)break;}if(!ok)continue;reps++;B h{};int c[128]{};string ct(no,'\0');for(int j=1;j<128;j++){c[j]=c[j&(j-1)]+a[__builtin_ctz(j)];if(c[j]==d){h[j>>6]|=U(1)<<(j&63);ct[ob[j]]++;}}for(auto&y:F)if(!((h[0]&y[0])|(h[1]&y[1]))){ok=0;break;}if(!ok)continue;allowed++;out.insert(ct);}while(next_permutation(a.begin(),a.end()));}
 assert(f);ofstream o(v[2],ios::binary);for(auto&s:out)o.write(s.data(),no);cout<<uniq<<" original orientations "<<reps<<" under fixed-representative stabilizer, "<<allowed<<" pass all monotone exclusions, "<<out.size()<<" different residual point-orbit capacities"<<endl;}
