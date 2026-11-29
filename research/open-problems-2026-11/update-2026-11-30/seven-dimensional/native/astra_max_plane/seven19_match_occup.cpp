#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
#include <utility>
using namespace std;const int D=13;using V=array<int,D>;struct Op{V v;vector<pair<int,int>>q;};vector<vector<V>>R(1300);map<pair<int,int>,vector<Op>>cache;long long visits=0,sols=0;int target[D];
vector<Op>&op(int i,int n){auto key=make_pair(i,n);if(cache.count(key))return cache[key];auto&os=cache[key];V v{};vector<int>m(R[i].size());auto f=[&](auto&&r,int lo,int h)->void{if(!h){Op z{v};for(int j=0;j<m.size();j++)if(m[j])z.q.emplace_back(j,m[j]);os.push_back(move(z));return;}for(int j=lo;j<R[i].size();j++){for(int k=0;k<D;k++)v[k]+=R[i][j][k];m[j]++;r(r,j,h-1);m[j]--;for(int k=0;k<D;k++)v[k]-=R[i][j][k];}};f(f,0,n);return os;}
int main(int ac,char**av){ifstream f(av[1]);for(int&i:target)f>>i;int n;f>>n;for(;n--;){int i,N;f>>i>>N;R[i].resize(N);for(auto&v:R[i])for(auto&x:v)f>>x;}int m;f>>m;for(int k=0;k<m;k++){int id,nn;f>>id>>nn;vector<pair<int,int>>pr(nn);for(auto &[i,c]:pr)f>>i>>c;sort(pr.begin(),pr.end(),[&](auto a,auto b){return op(a.first,a.second).size()<op(b.first,b.second).size();});vector<array<int,D>>upper(nn+1);for(int i=nn-1;i>=0;i--){auto&v=op(pr[i].first,pr[i].second);upper[i]=upper[i+1];for(int d=0;d<D;d++){int h=-100000;for(auto&z:v)h=max(h,z.v[d]);upper[i][d]+=h;}}
 V v{};vector<const Op*>pick;auto dfs=[&](auto&&r,int i)->void{visits++;for(int d=0;d<D;d++)if(v[d]+upper[i][d]<target[d])return;if(i==nn){cout<<id;for(int j=0;j<nn;j++)for(auto [u,m]:pick[j]->q)cout<<' '<<pr[j].first<<':'<<u<<':'<<m;cout<<'\n';sols++;return;}for(auto&x:op(pr[i].first,pr[i].second)){for(int d=0;d<D;d++)v[d]+=x.v[d];pick.push_back(&x);r(r,i+1);pick.pop_back();for(int d=0;d<D;d++)v[d]-=x.v[d];}};dfs(dfs,0);}cerr<<"profiles "<<m<<" occupation-nodes "<<visits<<" feasible "<<sols<<"\n";}
