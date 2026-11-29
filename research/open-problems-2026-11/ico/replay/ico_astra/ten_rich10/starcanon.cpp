#include<algorithm>
#include<array>
#include<vector>
#include<map>
#include<set>
#include<cassert>
#include<cstdlib>
#include<iostream>
#include<fstream>
#include<string>
using namespace std;using V=vector<int>;using P=array<int,11>;int perm(int m,const P&p){int v=0;for(;m;m&=m-1)v|=1<<p[__builtin_ctz(m)];return v;}
pair<V,P> canon(const V&H){P co{};for(int i=2;i<11;i++)co[i]=1;for(int it=0;it<11;it++){array<vector<V>,11>sig;for(int i=0;i<11;i++){for(int m:H)if(m>>i&1){V z;for(int t=m;t;t&=t-1)z.push_back(co[__builtin_ctz(t)]);sort(z.begin(),z.end());z.insert(z.begin(),__builtin_popcount(m));sig[i].push_back(z);}sort(sig[i].begin(),sig[i].end());sig[i].insert(sig[i].begin(),V{co[i]});}auto u=sig;sort(u.begin(),u.end());auto last=unique(u.begin(),u.end());P nc;for(int i=0;i<11;i++)nc[i]=lower_bound(u.begin(),last,sig[i])-u.begin();if(nc==co)break;co=nc;}
vector<V>grp(*max_element(co.begin(),co.end())+1);for(int i=0;i<11;i++)grp[co[i]].push_back(i);assert(grp[0].size()==2&&grp[0][0]==0&&grp[0][1]==1);V best;P win,pp;auto go=[&](auto&&self,int k,int off)->void{if(k==int(grp.size())){V r;for(int m:H)r.push_back(perm(m,pp));sort(r.begin(),r.end());if(best.empty()||r<best)best=r,win=pp;return;}auto g=grp[k];do{for(int j=0;j<int(g.size());j++)pp[g[j]]=off+j;self(self,k+1,off+g.size());if(!k)break;}while(next_permutation(g.begin(),g.end()));};go(go,0,0);return {best,win};}
struct Orig{string scope;int id;P pm;V H;};int main(int ac,char**av){assert(ac==4);ifstream f(av[1]);ofstream out(av[2]),spec(av[3]);string w;int i,h,n;map<V,Orig>old;map<V,Orig>rich;int closed=0,raw=0;while(f>>w>>i>>h>>n){V c(n);for(int&x:c)f>>x;auto[k,p]=canon(c);if(w!="rich"){old[k]={w,i,p,c};continue;}raw++;if(!rich.count(k))rich[k]={w,i,p,c};auto it=old.find(k);if(it==old.end()){auto &first=rich[k];P rr;for(int j=0;j<11;j++)rr[j]=find(first.pm.begin(),first.pm.end(),p[j])-first.pm.begin();set<int>xx(first.H.begin(),first.H.end()),yy;for(int m:c)yy.insert(perm(m,rr));assert(xx==yy);spec<<i<<" "<<first.id<<" "<<h<<" "<<n;for(auto j:rr)spec<<" "<<j;spec<<"\n";continue;}auto&o=it->second;P q;for(int j=0;j<11;j++)q[j]=find(o.pm.begin(),o.pm.end(),p[j])-o.pm.begin();set<int>x(o.H.begin(),o.H.end()),y;for(int m:c)y.insert(perm(m,q));assert(x==y);out<<i<<" "<<o.scope<<" "<<o.id;for(auto j:q)out<<" "<<j;out<<"\n";closed++;}cout<<"PASS literally verified complete incidence-star graph relabellings "<<closed<<" / "<<raw<<" at rich stratum, old generic star certificates distinct "<<old.size()<<" entire rich distinct positive-circuit hypergraphs "<<rich.size()<<endl;}
