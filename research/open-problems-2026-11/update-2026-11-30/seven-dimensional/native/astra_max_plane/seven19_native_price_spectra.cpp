// Original labels, fixed primitive signatures: independent exact multi-price bounds before any finite-graph CP search.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <map>
#include <set>
using namespace std;using U=uint64_t;using V=array<int,8>;using L=long long;
struct B{U a,b;};struct Sweep{int id,d;V row;};struct Price{array<array<int,256>,16>s{};};
int main(int ac,char**av){ifstream f(av[1]);ofstream o(av[2]);int K,np,na,nf,n;f>>K>>np>>na>>nf>>n;vector<V>aut(na);for(auto&a:aut)for(auto&i:a)f>>i;vector<B>F(nf);for(auto &v:F)f>>v.a>>v.b;vector<Price>y(K);for(auto&z:y){array<int,128>t{};for(int i=1;i<128;i++)f>>t[i];for(int i=0;i<16;i++)for(int m=1;m<256;m++)z.s[i][m]=z.s[i][m&(m-1)]+t[8*i+__builtin_ctz(m)];}
 vector<Sweep>A(n);for(auto&v:A){f>>v.id>>v.d;for(int&i:v.row)f>>i;}vector<vector<int>>R(np,vector<int>(K,-1000000000));long long nn=0,nok=0;
 for(auto&v:A){auto a=v.row;do{bool keep=true;for(auto &p:aut){int j=0;while(j<8&&a[p[j]]==a[j])j++;if(j<8&&a[p[j]]<a[j]){keep=false;break;}}if(!keep)continue;nn++;
 int h[128]{};array<unsigned char,16>mask{};for(int s=1;s<128;s++){h[s]=h[s&(s-1)]+a[__builtin_ctz((unsigned)s)];if(h[s]==v.d)mask[s/8]|=1u<<(s%8);}U b1=0,b2=0;for(int i=0;i<8;i++){b1|=U(mask[i])<<(8*i);b2|=U(mask[8+i])<<(8*i);}for(auto p:F)if(!(p.a&b1)&&!(p.b&b2)){keep=false;break;}if(!keep)continue;nok++;
 auto &r=R[v.id];for(int j=0;j<K;j++){const auto&s=y[j].s;int z=0;for(int b=0;b<16;b++)z+=s[b][mask[b]];r[j]=max(r[j],z);}
 }while(next_permutation(a.begin(),a.end()));}for(int i=0;i<np;i++){for(int k:R[i])o<<k<<' ';o<<'\n';}cerr<<"exact projected price native geometry "<<n<<' '<<nn<<' '<<nok<<' '<<K<<endl;}
