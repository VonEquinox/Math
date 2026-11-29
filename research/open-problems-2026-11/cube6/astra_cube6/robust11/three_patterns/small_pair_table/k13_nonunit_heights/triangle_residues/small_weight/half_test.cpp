#include <iostream>
#include <set>
#include <vector>
#include <array>
#include <map>
#include <algorithm>
#include <unordered_set>
#include <cstdint>
#include <fstream>
#include <cassert>
using U=uint64_t;
struct V{U w;unsigned p;bool operator<(V const&a)const{return w<a.w||(w==a.w&&p<a.p);}};
V cols[35];int per[120][15];
void gen(int n,int lo,U w,unsigned p,std::vector<V>&g){if(!n){g.push_back({w,p});return;}for(int j=lo;j<35;j++)gen(n-1,j,w+cols[j].w,p^cols[j].p,g);}
U canon(U v){U best=v;for(auto &p:per){U y=0;for(int i=0;i<15;i++)y|=((v>>(4*i))&15)<<(4*p[i]);best=std::min(best,y);}return best;}
int main(int argc,char**argv){assert(argc==4);std::ifstream f(argv[1]);for(int i=0;i<35;i++){int v;f>>cols[i].w>>cols[i].p;for(int j=0;j<5;j++)f>>v;}for(auto&p:per)for(int&i:p)f>>i;assert(f);std::ofstream o(argv[3]);for(int m=1;m<=atoi(argv[2]);m++){std::vector<V>g;gen(m,0,0,0,g);long long raw=g.size();std::sort(g.begin(),g.end());std::vector<V>a;for(auto x:g){if(!a.empty()&&a.back().w==x.w){assert(a.back().p==x.p);continue;}a.push_back(x);}g.clear();std::map<unsigned,std::vector<U>>classes;std::unordered_set<U>S,holes;S.reserve(a.size()*1.6);for(auto x:a){classes[x.p].push_back(x.w);S.insert(x.w);}long long tested=0;for(auto const&f:classes){auto &v=f.second;for(int i=0;i<v.size();i++)for(int j=i;j<v.size();j++){U s=v[i]+v[j];assert(!(s&UINT64_C(0x111111111111111)));U w=s>>1;tested++;if(!S.count(w))holes.insert(w);}}
 std::map<U,int>orb;for(U w:holes)orb[canon(w)]++;for(auto pr:orb)o<<m<<' '<<pr.first<<' '<<pr.second<<'\n';o.flush();std::cout<<"finished weight "<<m<<" raw "<<raw<<" native "<<S.size()<<" mod2-classes "<<classes.size()<<" doubled-checked "<<tested<<" doubled-true-outside "<<holes.size()<<" S5-orbits "<<orb.size()<<std::endl;}return 0;}
