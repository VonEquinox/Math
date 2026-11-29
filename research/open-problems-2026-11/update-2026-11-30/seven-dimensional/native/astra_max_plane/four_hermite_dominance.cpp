#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <unordered_map>
#include <queue>
using namespace std;
using A=array<int,4>;
int key(A a){return a[0]+(a[1]<<7)+(a[2]<<14)+(a[3]<<21);}
struct F{struct E{int v,c,rev;};vector<vector<E>>g;vector<int> l,j;F(int N):g(N),l(N),j(N){};void edge(int u,int v,int c){g[u].push_back({v,c,(int)g[v].size()});g[v].push_back({u,0,(int)g[u].size()-1});} int dfs(int u,int t,int cap){if(!cap||u==t)return cap;for(int&i=j[u];i<(int)g[u].size();++i){auto &e=g[u][i];if(e.c&&l[e.v]==l[u]+1){int z=dfs(e.v,t,min(cap,e.c));if(z){e.c-=z;g[e.v][e.rev].c+=z;return z;}}}return 0;}int flow(int s,int t){int r=0;for(;;){fill(l.begin(),l.end(),-1);queue<int>q;q.push(s);l[s]=0;while(!q.empty()){int u=q.front();q.pop();for(auto&e:g[u])if(e.c&&l[e.v]<0)l[e.v]=l[u]+1,q.push(e.v);}if(l[t]<0)return r;fill(j.begin(),j.end(),0);while(int x=dfs(s,t,1e9))r+=x;}}};
void run(int a,int b,int D){vector<A> v;unordered_map<int,int>ix;for(int x=0;x*2<=D;x++)for(int y=0;x*2+y*3<=D;y++)for(int z=0;x*2+y*3+z*4<=D;z++)for(int w=0;2*x+3*y+4*z+5*w<=D;w++){A h={x,y,z,w};ix[key(h)]=v.size();v.push_back(h);}int N=v.size(),s=N,t=N+1,ns=0,nt=0;F f(N+2);for(int j=0;j<N;++j){auto h=v[j];int ra=h[0]+2*h[1]+3*h[2]+4*h[3],rb=h[0]+2*h[1]+2*h[2]+3*h[3];if(ra>=a)f.edge(s,j,1),++ns;if(rb<b)f.edge(j,t,1),++nt;for(int i=0;i<4;++i)if(h[i]){auto z=h;--z[i];if(i)++z[i-1];f.edge(j,ix[key(z)],1000000);}}int m=f.flow(s,t);cout<<a<<' '<<b<<' '<<D<<": states "<<N<<", sources "<<ns<<", usable sinks "<<nt<<", unmatched "<<ns-m<<endl;}
int main(int argc,char**v){int k=argc>1?atoi(v[1]):79,c=argc>2?atoi(v[2]):4;for(int r=c;r<=min(k/6,(2*k-c)/10);++r)run(k-4*r,k-6*r,2*k-c-10*r);return 0;}
