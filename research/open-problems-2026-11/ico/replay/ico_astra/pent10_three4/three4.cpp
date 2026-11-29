// A complete actual-coordinate chirotope catalogue for two rich native carriers of sizes at least 5 and 4 among ten distinct points of RP2, neither size exceeds five. All orientations of the representatives are tested. Generic labels L, M sort the actual points on each axis; no order on the unknown outer is imposed. Primary tests use only the punctured, ten-slot z+p*q >= 11 and ordinary 31-image necessities, not four-dimensional unpunctured capacities.
#include <iostream>
#include <fstream>
#include <vector>
#include <array>
#include <set>
#include <map>
#include <algorithm>
#include <cstdint>
#include <cassert>
#include <string>
#include <numeric>
#include <functional>
using namespace std;using I=int64_t;using V=array<I,3>;using S=array<int8_t,120>;int sg(I x){return(x>0)-(x<0);}int pop(int m){return __builtin_popcount(unsigned(m));}int at[10][10][10],order[10][10][10];
I det(V a,V b,V c){return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]);}
set<S> allS;set<vector<int>> words;int fkind;long long nraw=0;
void put(vector<V>p){assert(p.size()==10);S s;for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++)s[at[i][j][k]]=sg(det(p[i],p[j],p[k]));allS.insert(s);nraw++;}
void family(bool shared,int nl,vector<int>Y,bool two,int r=0,int z=0){
 bool one=shared?nl+Y.size()+1<10:nl+Y.size()<10;assert((shared?1:0)+nl+Y.size()+int(one)+int(two)==10);
 sort(Y.begin(),Y.end());if(unique(Y.begin(),Y.end())!=Y.end())return;
 vector<int>W;if(one){for(int y:Y)W.push_back(-y);if(two){for(int y:Y)W.push_back(z-r*y);if(r!=1)W.push_back(0);}}
 vector<int>sKey={fkind,r<0?-1:r==0?0:r==1?1:2,sg(r-1),z==0};for(int a:W)for(int b:W)sKey.push_back(sg(a-b));if(two)for(int s:Y)sKey.push_back(sg((r-1)*s-z)); // det(M_j,W1,W2)
 if(!words.insert(sKey).second)return;
 auto lex=[&](const vector<int>&x){vector<V>p;if(shared)p.push_back({1,0,0});for(int v:x)p.push_back({v,1,0});for(int y:Y)p.push_back({8*y,0,1});if(one)p.push_back({0,1,1});if(two)p.push_back({8*z,1,r});put(p);};
 if(!one){vector<int>x(nl);iota(x.begin(),x.end(),0);lex(x);return;}sort(W.begin(),W.end());W.erase(unique(W.begin(),W.end()),W.end());vector<int>x;int K=W.size();
 auto rec=[&](auto&&self,int c)->void{if(x.size()==nl){lex(x);return;}if(c>2*K)return;int l=x.size();if(c%2){self(self,c+1);x.push_back(8*W[c/2]);self(self,c+1);}else{int base=c?8*W[c/2-1]:8*W[0]-7;for(int n=0;n<=nl-l;n++){self(self,c+1);x.push_back(base+n+1);}}x.resize(l);};rec(rec,0);
}
void gen(int kind){
 fkind=kind;if(kind==0){family(false,5,{0,1,2,3,4},false);return;}if(kind==1){family(false,5,{0,1,2,3},false);return;}if(kind==2){family(true,4,{0,1,2,3},false);return;}
 int G[]={0,1,2,3,4,8};
 if(kind==3){for(int a:G)for(int b:G)if(a&&b)family(true,4,{0,a,a+b},true,1,4);return;}
 int r=kind==4?16:kind==5?-16:-1;
 for(int nz:{2,3})for(int a:G)for(int b:G)for(int mask=0;mask<(1<<nz);mask++){vector<int>v;int exp[]={0,a,a+b};for(int j=0;j<nz;j++)v.push_back((mask>>j&1?-1:1)*(1<<exp[j]));if(nz==2)v.push_back(0);family(true,4,v,true,r,0);}
}
struct Cand{int m,p;bool sh;};map<int,vector<int>> occ;const vector<int>&locations(int m,int p){p=min(p,p^m);int key=(m<<10)|p;auto it=occ.find(key);if(it!=occ.end())return it->second;vector<int>w;for(int t=0;t<512;t++)if((t&m)==p||(t&m)==(p^m))w.push_back(t);return occ.emplace(key,move(w)).first->second;}

void make(int kind){
 if(kind==0){vector<V>p={{1,0,0}};for(int i=0;i<3;i++)p.push_back({i+1,1,0});for(int i=0;i<3;i++)p.push_back({i+1,0,1});for(int i=0;i<3;i++)p.push_back({i+1,-1,-1});S s;for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++)s[at[i][j][k]]=sg(det(p[i],p[j],p[k]));int arr[3][3][3]{};
 auto r=[&](auto&&r,int d)->void{if(d==27){allS.insert(s);nraw++;return;}int i=d/9,j=d/3%3,k=d%3,a=-1;if(i)a=max(a,arr[i-1][j][k]);if(j)a=max(a,arr[i][j-1][k]);if(k)a=max(a,arr[i][j][k-1]);for(int v=a;v<=1;v++){if(!v&&(i&&!arr[i-1][j][k]||j&&!arr[i][j-1][k]||k&&!arr[i][j][k-1]))continue;arr[i][j][k]=v;s[at[1+i][4+j][7+k]]=v;r(r,d+1);}};r(r,0);return;}
 ifstream f("pent10_three4/reinsert.dat");assert(f);int idx,nf;while(f>>idx>>nf){vector<pair<int,int>>P(nf);for(auto&[a,b]:P)f>>a>>b;S s{};for(int a=0;a<9;a++)for(int b=a+1;b<9;b++)for(int c=b+1;c<9;c++){int v;f>>v;s[at[a][b][c]]=v;}if(idx%6!=kind-1)continue;auto d=[&](int a,int b,int c){return a==b||a==c||b==c?0:s[at[a][b][c]]*order[a][b][c];};for(auto[F,G]:P){int a=__builtin_ctz(F),b=__builtin_ctz(F&(F-1)),c=__builtin_ctz(G),e=__builtin_ctz(G&(G-1));int x[9],y0[9],i0[3],n=0;for(int i=0;i<9;i++){x[i]=d(c,e,i)*d(c,e,a);y0[i]=d(a,b,i)*d(a,b,c);if(x[i]&&y0[i])i0[n++]=i;}assert(n==3);int gr=d(a,c,e)*d(b,a,c);
 for(int u=1;u<=3;u++)for(int v=1;v<=3;v++)for(int w=1;w<=3;w++){if(min({u,v,w})!=1||max({u,v,w})==3&&(u!=2&&v!=2&&w!=2))continue;int y[9];copy(y0,y0+9,y);y[i0[0]]*=u;y[i0[1]]*=v;y[i0[2]]*=w;bool ok=1;
 for(int i=0;i<9&&ok;i++)for(int j=i+1;j<9;j++){int h=gr*sg(x[i]*y[j]-x[j]*y[i]),A1=d(a,c,e)*d(b,i,j),A2=-d(b,c,e)*d(a,i,j),B1=d(a,b,e)*d(c,i,j),B2=-d(a,b,c)*d(e,i,j);if(A1*A2>=0&&sg(A1+A2)!=h||B1*B2>=0&&sg(B1+B2)!=h){ok=0;break;}s[at[i][j][9]]=h;}if(ok){allS.insert(s);nraw++;}}}}}

int main(int ac,char**av){assert(ac==3);int c0=0;for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++){int a[]={i,j,k};do{int x=a[0],y=a[1],z=a[2];at[x][y][z]=c0;order[x][y][z]=((x>y)+(x>z)+(y>z))%2?-1:1;}while(next_permutation(a,a+3));c0++;}int knd=stoi(av[1]);make(knd);cout<<"PASS source case "<<knd<<" actual contact-point charts before/after exact 120-sign dedup "<<nraw<<" "<<allS.size()<<" base weak-axis types "<<words.size()<<endl;
 ofstream out(av[2]);map<pair<int,int>,long long>freq;set<vector<int>> seen;int nc=0;long long nout=0;
 for(auto&s:allS){int nc1=nc++;auto d=[&](int i,int j,int k)->int{return i==j||i==k||j==k?0:s[at[i][j][k]]*order[i][j][k];};bool consistent=1;for(int a=0;a<10&&consistent;a++)for(int b=0;b<a&&consistent;b++){int L=0;for(int i=0;i<10;i++)if(!d(a,b,i))L|=1<<i;if(pop(L)>5){consistent=0;break;}if(pop(L)>2)for(int x=0;x<10&&consistent;x++)if(x!=a&&(L>>x&1))for(int y=0;y<10;y++)if(bool(L>>y&1)!=!d(a,x,y)){consistent=0;break;}}if(!consistent)continue;vector<Cand>B;array<uint8_t,512> H{},N{};vector<pair<int,int>>ps;for(int i=0;i<10;i++)for(int j=i+1;j<10;j++){int pos=0,mem=0;for(int t=0;t<10;t++){int v=d(i,j,t);if(v)mem|=1<<t;if(v>0)pos|=1<<t;}ps.push_back({mem,pos});}
 auto add=[&](int m,int p,bool sh){B.push_back({m,p,sh});for(int a:locations(m,p)){H[a]+=sh;N[a]++;}};
 for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++){int q=(1<<i)|(1<<j)|(1<<k);int v=d(i,j,k);if(!v){int t=0;while(!d(i,j,t))t++;int p=((d(j,k,t)<0)<<i)|((d(k,i,t)<0)<<j)|((d(i,j,t)<0)<<k);add(q,p,1);}else for(int l=k+1;l<10;l++){int x=d(j,k,l),y=-d(i,k,l),z=d(i,j,l),w=-v;if(!x||!y||!z)continue;int p=((x<0)<<i)|((y<0)<<j)|((z<0)<<k)|((w<0)<<l);add(q|(1<<l),p,0);}}
 for(int w=0;w<512;w++){int t=H[w],n=N[w];if(t<6||n<31)continue;bool pass=1;for(auto[m,p]:ps){int z=10-pop(m),q=pop(m&(w^p));if(z+(10-z-q)*q<11){pass=0;break;}}if(!pass)continue;freq[{t,n}]++;if(!(t==6&&n==35))continue;vector<int>C;for(auto c:B)if((w&c.m)==c.p||(w&c.m)==(c.p^c.m))C.push_back(c.m);sort(C.begin(),C.end());assert(C.size()==n);map<int,int>planes;for(int u:C)if(pop(u)==3){int a=__builtin_ctz(u),b=__builtin_ctz(u&(u-1)),L=0;for(int v=0;v<10;v++)if(!d(a,b,v))L|=1<<v;planes[L]++;}bool ok=planes.size()==3;for(auto[L,k]:planes)ok=ok&&pop(L)==4&&k==2;if(!ok)continue;if(seen.insert(C).second){out<<nc1<<" "<<w<<" "<<t<<" "<<n;for(int x:C)out<<" "<<x;out<<"\n";nout++;}}}
 cout<<"PASS 5+4 or 5+5 exact physical coordinate family "<<knd<<", sign vectors tested "<<nc*512ll<<", filtered hist h/N";for(auto[k,v]:freq)cout<<" "<<k.first<<"/"<<k.second<<":"<<v;cout<<" retained exact-labelled top tier "<<nout<<endl;}
