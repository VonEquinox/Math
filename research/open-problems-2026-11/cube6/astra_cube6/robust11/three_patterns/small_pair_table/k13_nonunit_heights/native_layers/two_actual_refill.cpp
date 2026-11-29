#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;using W=uint64_t;using C=array<int,7>;struct Row{int d;C c;W hit;};W Q=W(1)<<3;vector<Row>cat;map<W,Row>allp;inline W bit(int i){return W(1)<<i;}
W hits(int d,C const&c){W out=0;for(int s=1;s<64;s++){int v=0;for(int i=0;i<6;i++)if(s>>i&1)v+=c[i];if(v==d)out|=bit(s);}return out;}
constexpr int p=65537;int inv[p];int norm(long long x){x%=p;return x<0?x+p:x;}
struct E{int r=0,a[7][7]{};void add(int s,int aug){int b[7]{};for(int i=0;i<6;i++)b[i]=s>>i&1;b[6]=aug;for(int i=0;i<=6;i++)if(b[i]){if(!a[i][i]){int d=inv[b[i]];for(int j=i;j<=6;j++)a[i][j]=norm((long long)d*b[j]);r++;return;}int t=b[i];for(int j=i;j<=6;j++)b[j]=norm(b[j]-(long long)t*a[i][j]);}}};
unordered_map<W,bool>C1,C2;
bool solv(W s,int want){auto &M=want?C1:C2;auto it=M.find(s);if(it!=M.end())return it->second;E A,B;for(W w=s;w;w&=w-1){int v=__builtin_ctzll(w);A.add(v,0);B.add(v,1);if(A.r<B.r)return M[s]=false;}int r=A.r;A.add(3,0);B.add(3,1);bool ans=want?(A.r==B.r):((B.r>r)||(A.r>r));return M[s]=ans;}
int main(int ac,char**av){int z;ifstream g(av[1]);C c{};W hm;while(g>>z){for(int i=0;i<6;i++)g>>c[i];g>>hm;sort(c.begin(),c.begin()+6);do{W m=hits(z,c);if(m&Q){c[6]=2*z;for(int i=0;i<6;i++)c[6]-=c[i];allp.emplace(m,Row{z,c,m});}}while(next_permutation(c.begin(),c.begin()+6));}for(auto it:allp)cat.push_back(it.second);inv[1]=1;for(int i=2;i<p;i++)inv[i]=p-(long long)(p/i)*inv[p%i]%p;
 for(int j=2;j<ac;j++){ifstream f(av[j]);string l;getline(f,l);vector<Row>R;while(f>>z){for(int i=0;i<7;i++)f>>c[i];R.push_back({z,c,hits(z,c)});}assert(R.size()==32);int h[64]{};for(auto&r:R)for(W m=r.hit;m;m&=m-1)h[__builtin_ctzll(m)]++;int height=h[3];W tight=0,plus=0;for(int s=1;s<64;s++)if(s!=3){if(h[s]==13)tight|=bit(s);if(h[s]==14)plus|=bit(s);assert(h[s]>=13);}long long first0=0,pass=0;set<int> reached;for(int a=0;a<32;a++)for(int b=a+1;b<32;b++){W x=R[a].hit,y=R[b].hit;int removed=(bool)(x&Q)+(bool)(y&Q);W both=tight&x&y;W one=(tight&(x|y))|(plus&x&y);for(int nw=1;nw<=2;nw++){int goal=height-removed+nw;if(goal==height||reached.count(goal))continue;for(auto const&u:cat)if(!(both&~u.hit)){first0++;W need=both|(one&~u.hit);if(!solv(need,nw-1))continue;pass++;cout<<"TRUE "<<height<<" to "<<goal<<" removed "<<a<<' '<<b<<" primary "<<u.d;for(auto j:u.c)cout<<' '<<j;cout<<" leftover "<<need<<" second q "<<nw-1<<endl;reached.insert(goal);break;}}}cout<<"COMPLETE radius2(mandatory >=1 q hitter in replacement pair) source "<<height<<" independently maximal primary rows meeting q "<<cat.size()<<" branch bound "<<first0<<" successful goals "<<reached.size()<<" affine mask cache "<<C1.size()<<' '<<C2.size()<<endl;}return 0;}
