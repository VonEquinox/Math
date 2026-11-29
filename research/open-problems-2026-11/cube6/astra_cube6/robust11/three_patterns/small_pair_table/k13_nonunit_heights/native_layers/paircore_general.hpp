// Native graph inversion. Ordinary integer arithmetic, no LP, no Walsh basis, no frozen orientation files.
// argv input format file with lines: shape_name targetk holeh n5 n41 n32 n311 n221 n2111 ncuts.
// All seven singleton demands exactly k are assumed here, not inferred. The possible marked edge is arbitrary.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
using I7=array<int,7>;using I21=array<int,21>;using I35=array<int,35>;using L=long long;
using B=I7;using U=uint32_t;
int mode=0;struct Row{B c{};I7 S{};I21 P{};I35 T{};int type;};vector<Row> rr;vector<int>fam[7];map<B,int> idx;int ep[7][7],tc[35][3],te[35][3],edgeP[21][2],sub[128];vector<vector<int>>perm;vector<array<unsigned short,462>>act;vector<int> rootG;I7 ones;I21 pairs;I35 tris;I7 hist,sig,d,lo,up,trone,odeg,y;I21 two,m0,X,cap,Ori;int k,h,T,P,b,z;I7 cnt{};string name;vector<int>ord,selected;bool got=false,control=false;int pin=-1;L seen=0,degree=0,modokay=0,ge=0,trues=0,orient=0,yes=0;
int pv(const B&c,int s){int t=0;for(int i=0;i<7;i++)if(s>>i&1)t+=c[i];return t==1;}
void init(){int E=0,F=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){ep[i][j]=ep[j][i]=E;edgeP[E][0]=i;edgeP[E++][1]=j;}for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int u=j+1;u<7;u++){tc[F][0]=i;tc[F][1]=j;tc[F][2]=u;te[F][0]=ep[i][j];te[F][1]=ep[i][u];te[F++][2]=ep[j][u];}B C;auto wr=[&](auto&&self,int i,int rem)->void{if(i<6){for(int v=0;v<=rem;v++){C[i]=1-v;self(self,i+1,rem-v);}return;}C[i]=1-rem;Row R;R.c=C;map<int,int>M;for(int v:C)M[1-v]++;R.type=M[5]?0:M[4]?1:M[3]&&M[2]?2:M[3]?3:M[2]>=2?4:M[2]?5:6;for(int i=0;i<7;i++)R.S[i]=C[i]==1;for(int e=0;e<21;e++)R.P[e]=C[edgeP[e][0]]+C[edgeP[e][1]]==1;for(int t=0;t<35;t++)R.T[t]=C[tc[t][0]]+C[tc[t][1]]+C[tc[t][2]]==1;int j=rr.size();idx[C]=j;fam[R.type].push_back(j);rr.push_back(R);};wr(wr,0,5);assert(rr.size()==462);assert(fam[0].size()==7&&fam[1].size()==42&&fam[6].size()==21);
I7 G{0,1,2,3,4,5,6};do{array<unsigned short,462>x;for(int i=0;i<462;i++){B B1;for(int j=0;j<7;j++)B1[j]=rr[i].c[G[j]];x[i]=idx.at(B1);}act.push_back(x);rootG.push_back(rootG.size());}while(next_permutation(G.begin(),G.end()));}
void add(int j,int f){for(int i=0;i<7;i++)ones[i]+=f*rr[j].S[i];for(int i=0;i<21;i++)pairs[i]+=f*rr[j].P[i];for(int i=0;i<35;i++)tris[i]+=f*rr[j].T[i];}
// Enumerate all loopless bounded integer multigraphs with the specified degrees. Temporary count vector initially all zero.
template<class F> bool graphs(I7 s,const I21&ub,I21&m,F&&finish){
 auto step=[&](auto&&self)->bool{int r=-1,mind=99;for(int i=0;i<7;i++)if(s[i]){int total=0,nc=0;for(int j=0;j<7;j++)if(j!=i&&s[j]){int a=min(s[j],ub[ep[i][j]]-m[ep[i][j]]);total+=a;nc+=a>0;}if(total<s[i])return false;if(nc<mind)r=i,mind=nc;}if(r<0)return finish();int orig=s[r];s[r]=0;auto assign=[&](auto&&a,int j,int left)->bool{if(!left)return self(self);if(j>=7)return false;if(j==r)return a(a,j+1,left);int capacity=0;for(int t=j;t<7;t++)if(t!=r)capacity+=min(s[t],ub[ep[r][t]]-m[ep[r][t]]);if(capacity<left)return false;int e=ep[r][j];for(int q=0;q<=min(left,min(s[j],ub[e]-m[e]));q++){s[j]-=q;m[e]+=q;bool v=a(a,j+1,left-q);s[j]+=q;m[e]-=q;if(v)return true;}return false;};bool ok=assign(assign,0,orig);s[r]=orig;return ok;};return step(step);}
bool materialize(int marked){vector<int>deck=selected;I7 ny=y;auto go=[&](auto&&self,int e)->bool{if(e==21){if(*max_element(ny.begin(),ny.end()))return false;vector<int>w(128);for(int j:deck)for(int v=1;v<128;v++)w[v]+=pv(rr[j].c,v);int mark=(1<<edgeP[marked][0])|(1<<edgeP[marked][1]);for(int v=1;v<127;v++){if(v==mark||v==(127^mark)){assert(w[v]==h);}else if(w[v]<k)abort();}for(int i=0;i<7;i++)assert(w[1<<i]==sig[i]);assert(deck.size()==accumulate(cnt.begin(),cnt.end(),0));cout<<"TRUE "<<name<<" marked "<<mark<<" original unit ids";for(int j:deck)cout<<' '<<j;cout<<endl;return true;}
 int a=edgeP[e][0],s=edgeP[e][1],old=deck.size();B cut{};cut[a]=cut[s]=1;for(int j=0;j<X[e];j++)deck.push_back(idx.at(cut));int p0=deck.size();
 for(int m=0;m<=Ori[e];m++){int n=Ori[e]-m;if(m>ny[a]||n>ny[s])continue;B R;R.fill(1);R[a]=0;R[s]=-3;for(int j=0;j<m;j++)deck.push_back(idx.at(R));R[a]=-3;R[s]=0;for(int j=0;j<n;j++)deck.push_back(idx.at(R));ny[a]-=m;ny[s]-=n;bool ok=self(self,e+1);ny[a]+=m;ny[s]+=n;deck.resize(p0);if(ok)return true;}deck.resize(old);return false;};return go(go,0);}
bool checkorientation(int q){for(int a=1;a<127;a++){int deg=0;for(int i=0;i<7;i++)if(a>>i&1)deg+=y[i];for(int e=0;e<21;e++)if((a>>edgeP[e][0]&1)&&(a>>edgeP[e][1]&1))deg-=Ori[e];if(deg<0)return false;}orient++;assert(materialize(q));got=true;yes++;return true;}
void setup(){b=cnt[1];z=cnt[6];sig.fill(k);got=false;seen=degree=modokay=ge=trues=orient=yes=0;P=T=0;int sc=0;for(int i=0;i<7;i++){auto &r=rr[fam[i].front()];sc+=accumulate(r.S.begin(),r.S.end(),0)*cnt[i];P+=accumulate(r.P.begin(),r.P.end(),0)*cnt[i];T+=accumulate(r.T.begin(),r.T.end(),0)*cnt[i];}P-=20*k+h;T-=35*k;assert(P>=0&&T>=0&&sc==7*k+int(mode!=0));ord.clear();for(int t:{2,4,3,5,0})for(int i=0;i<cnt[t];i++)ord.push_back(t);}
