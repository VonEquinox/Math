#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <fstream>
#include <set>
#include <map>
#include <vector>
using namespace std;using B=unsigned;using A=array<B,4>;const vector<vector<int>> P={{4,3},{4,4},{3,3},{4,2},{3,2,1},{4,2,1},{2,2,2},{4,1,1}};A W[62];int pc(B a){return __builtin_popcount(a);}A add(A a,A b){return{a[0]|b[0],a[1]|b[1],a[2]|b[2],a[3]|b[3]};}B hit(A a){return a[0]&a[1]&a[2]&a[3];}map<B,int>D;B base;int ind[6];void rec(A a,int k,int id){B m=hit(a)&~base;if(k==0||pc(m)>k){auto it=D.find(m);if(it==D.end()||it->second>k)D[m]=k;}if(k==4)return;for(int i=id;i<62;i++){ind[k]=i;rec(add(a,W[i]),k+1,i+1);}}
struct X{B m;int k,b;};vector<X>L[5];int cnt[5],best,bias;vector<int>p;B qbest;void join(int d,B v,int k){if(d==int(p.size())){int u=bias+pc(v)-k;if(u>best)best=u,qbest=v;return;}int rem=0;for(int i=d+1;i<int(p.size());i++)rem+=L[p[i]][0].b;for(auto x:L[p[d]]){if(bias+pc(v)-k+x.b+rem<=best)break;int next=pc(x.m&~v)-x.k;if(next<0)continue;join(d+1,v|x.m,k+x.k);}}
int main(int n,char**av){ifstream f(av[1]);ofstream o(av[2]);int S[30],D0[62],N;for(int&v:S)f>>v;for(int i=0;i<62;i++){f>>D0[i];for(int j=0;j<30;j++)if((D0[i]&S[j])==D0[i]){int x=S[j];for(int s=0;s<4;s++){int q=x&-x;x-=q;if(D0[i]&q)W[i][s]|=1u<<j;}}}f>>N;vector<map<int,int>>hist(P.size());int m,a,b,z;for(int it=0;it<N;it++){f>>a>>b>>z;A s=add(W[a],W[b]);base=hit(s);D.clear();rec(s,0,0);for(int k=0;k<=4;k++){L[k].clear();for(auto y:D)if(y.second<=k)L[k].push_back({y.first,y.second,pc(y.first)-y.second});sort(L[k].begin(),L[k].end(),[](X x,X y){return x.b>y.b;});}
 for(int q=0;q<int(P.size());q++){p=P[q];bias=pc(base);for(int f:p)bias+=f;best=bias;qbest=base;for(int m:p)best+=L[m][0].b;hist[q][best]+=z;if(best>=11)o<<q<<" "<<it<<" "<<a<<" "<<b<<" "<<best<<" "<<qbest<<endl;}}
 for(int q=0;q<int(P.size());q++){cout<<"axis groups";for(int s:P[q])cout<<" "<<s;cout<<" sharp support relaxation hist";for(auto h:hist[q])cout<<" "<<h.first<<":"<<h.second;cout<<endl;}}
