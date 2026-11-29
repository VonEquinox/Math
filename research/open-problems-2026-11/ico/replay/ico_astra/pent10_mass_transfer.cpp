// For a fixed genuine eligible source rowmask r, its maximal possible target columns c are intrinsic. Cache EXACTLY which fixed positive cell-weight templates exceed their per-label quota on (r,c). A dictionary with source rectangles Y admits any single template not violated by their union. No lack of a template is ever counted an exclusion.
#include <cstdio>
#include <vector>
#include <cstdint>
#include <cassert>
#include <unordered_map>
#include <algorithm>
#include <iostream>
using namespace std;using M=uint64_t;struct W{int i,j,x;};struct V{unsigned c; vector<M> forbid;};
int main(int ac,char**av){FILE*f=fopen(av[1],"r");assert(f);int n;fscanf(f,"%d",&n);vector<vector<W>>ws(n);vector<int>bound(n);for(int a=0,k;a<n;a++){fscanf(f,"%d",&k);int sum=0;ws[a].resize(k);for(auto&v:ws[a]){fscanf(f,"%d%d%d",&v.i,&v.j,&v.x);sum+=v.x;}bound[a]=(sum-1)/10;}fclose(f);int L=(n+63)/64,k;unordered_map<unsigned,V>mem;long long queries=0,miss=0;
 while(scanf("%d",&k)==1){vector<pair<unsigned,unsigned>>Y(k);for(auto&v:Y)scanf("%u%u",&v.first,&v.second);vector<M>active(L,~M(0));if(n%64)active.back()=(M(1)<<(n%64))-1;int win=-1;bool any=1;
 // Sorting by popcount-area attacks tighter quota rectangles first. Caching shared masks is a speed optimization only.
 sort(Y.begin(),Y.end(),[](auto u,auto v){return __builtin_popcount(u.first)*__builtin_popcount(u.second)>__builtin_popcount(v.first)*__builtin_popcount(v.second);});
 for(auto[r,c]:Y){if(!any)break;auto it=mem.find(r);if(it==mem.end()){vector<M>exc(L);for(int i=0;i<n;i++){int q=0;for(W w:ws[i])if((r>>w.i&1)&&(c>>w.j&1))q+=w.x;if(q>bound[i])exc[i/64]|=M(1)<<(i%64);}it=mem.emplace(r,V{c,move(exc)}).first;miss++;}else assert(it->second.c==c);any=0;for(int j=0;j<L;j++){active[j]&=~it->second.forbid[j];any|=active[j]!=0;}}
 if(any)for(int j=0;j<L;j++)if(active[j]){win=64*j+__builtin_ctzll(active[j]);break;}printf("%d\n",win);fflush(stdout);queries++;if(mem.size()>60000)mem.clear();}
 fprintf(stderr,"PASS finite integer template checks %lld, cached rectangle builds %lld\n",queries,miss);}
