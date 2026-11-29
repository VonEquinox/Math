// Bare integer feasibility for a fixed list of slot orbits; no LP/linear relaxation.
// Permanently choose the smallest remaining selected ID of one required group;
// allow the same actual plane repeatedly. All 63 original deficits are retained.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U x){return __builtin_popcountll(x);}using Dem=array<int,63>;struct Group{int q;vector<int>c;};vector<U>A;long long nd=0;vector<int>S,w;bool dfs(vector<Group>g,Dem d){
 ++nd;int n=g.size();array<int,63>mx{};vector<U>un(n);int rem=0;for(int i=0;i<n;i++){rem+=g[i].q;for(int j:g[i].c)un[i]|=A[j];for(U z=un[i];z;z&=z-1)mx[__builtin_ctzll(z)]+=g[i].q;}
 U tight=0,need=0;for(int i=0;i<63;i++){if(d[i]>mx[i])return false;if(d[i]>0){need|=1ULL<<i;if(d[i]==mx[i])tight|=1ULL<<i;}}
 if(!need){w=S;for(auto&v:g)for(int k=0;k<v.q;k++)w.push_back(v.c[0]);return true;}
 for(int t=0;t<n;t++){U f=tight&un[t];auto&v=g[t].c;v.erase(remove_if(v.begin(),v.end(),[&](int j){return (A[j]&f)!=f;}),v.end());if(v.empty())return false;}
 vector<U>test={need,tight};for(auto&v:g){U y=0;for(int j:v.c)y|=A[j];test.push_back(need&~y);}for(int k=2;k<=7;k++){U b=0;for(int i=0;i<63;i++)if(d[i]>=k)b|=1ULL<<i;test.push_back(b);}for(U z:test)if(z){int nt=0;for(U r=z;r;r&=r-1)nt+=d[__builtin_ctzll(r)];for(auto&v:g){int u=0;for(int j:v.c)u=max(u,pc(z&A[j]));nt-=v.q*u;}if(nt>0)return false;}
 int t=0;for(int i=1;i<n;i++)if(g[i].c.size()<g[t].c.size())t=i;auto v=g[t];g.erase(g.begin()+t);
 for(int j=0;j<v.c.size();j++){int id=v.c[j];Dem e=d;for(U u=A[id]&need;u;u&=u-1)e[__builtin_ctzll(u)]--;if(v.q>1)g.push_back({v.q-1,vector<int>(v.c.begin()+j,v.c.end())});S.push_back(id);if(dfs(g,e))return true;S.pop_back();if(v.q>1)g.pop_back();}return false;}
int main(int ac,char**av){ifstream f("nonedge.bin",ios::binary);U z;while(f.read((char*)&z,8))A.push_back(z);vector<Dem>D;ifstream ff(string(av[1])+".graphs");int i,m,c,p,n;while(ff>>i>>m>>c>>p>>n){D.emplace_back();for(int&d:D.back())ff>>d;}ifstream fp(av[2]);int G,o,opt=0;while(fp>>G>>o>>n){vector<Group>g;for(int i=0;i<n;i++){int t,q,s;fp>>t>>q>>s;g.push_back({q,vector<int>(s)});}for(auto&v:g){for(int&j:v.c)fp>>j;sort(v.c.begin(),v.c.end());}++opt;S.clear();if(dfs(g,D[G])){cout<<"YES "<<G<<' '<<o<<" ids ";for(int j:w)cout<<j<<' ';cout<<endl;return 1;}}cout<<"ALL "<<opt<<" original 63-point domains rigorously empty, native integer recursive nodes "<<nd<<endl;return 0;}
