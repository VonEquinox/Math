#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
#include <numeric>
#include <fstream>
#include <string>
#include <iostream>
#include <cassert>
using namespace std;const int K=9;using V=vector<int>;
int a[22][K],b[30][K],z[660][K],privv[660][K],hv[660][K];int nv=0;using Q=array<int,5>;int rr[22],pick[22];unsigned proper[22];int cnt;FILE*fw;bool put=false;void clause(const V&c){++cnt;if(put){for(int x:c)fprintf(fw,"%d ",x);fputs("0\n",fw);}}void binary(int x,int y){++cnt;if(put)fprintf(fw,"%d %d 0\n",x,y);}void triple(int x,int y,int z){++cnt;if(put)fprintf(fw,"%d %d %d 0\n",x,y,z);}void one(int x){++cnt;if(put)fprintf(fw,"%d 0\n",x);}
int main(int ac,char**av){assert(ac==4);int h,n,var,np,cap=atoi(av[2]),ns;unsigned t,bm;ifstream f(av[1]);f>>h>>n>>var>>np>>t>>bm;assert(h==22&&n==30&&var==12);for(int i=0;i<h;i++){unsigned lo,hi;f>>rr[i]>>hi>>lo;pick[i]=rr[i]>=0&&((cap>>rr[i])&1);proper[i]=pick[i]?lo:hi;}vector<Q>P(np);for(auto &q:P)for(int &v:q)f>>v;V anc;int raw,k;f>>ns;for(int i=0;i<ns;i++){f>>raw>>k;V g(k);for(int &v:g)f>>v;if(raw==cap)anc=g;}assert(f&&anc.size()>=6&&anc.size()<=9);auto valid=[&](int e){return bool(proper[e/30]>>(e%30)&1);};for(size_t i=0;i<anc.size();i++){assert(valid(anc[i]));for(size_t j=0;j<i;j++)assert(!valid(30*(anc[i]/30)+anc[j]%30)||!valid(30*(anc[j]/30)+anc[i]%30));}
 auto emit=[&](){nv=cnt=0;for(auto&u:a)for(int&x:u)x=++nv;for(auto&u:b)for(int&x:u)x=++nv;
 for(int e=0;e<660;e++){int i=e/30,j=e%30;if(!valid(e)){for(int k=0;k<K;k++)binary(-a[i][k],-b[j][k]);continue;}for(int k=0;k<K;k++)z[e][k]=++nv,privv[e][k]=++nv,hv[e][k]=++nv;clause(V(z[e],z[e]+K));for(int k=0;k<K;k++){int v=z[e][k],w=privv[e][k],u=hv[e][k];triple(-a[i][k],-b[j][k],v);binary(-v,a[i][k]);binary(-v,b[j][k]);binary(-w,v);V g{w,-v};for(int l=0;l<K;l++)if(l!=k){g.push_back(z[e][l]);binary(-w,-z[e][l]);}clause(g);binary(-u,v);binary(-w,u);}for(int k=0;k<K;k++)for(int l=0;l<k;l++){V g(hv[e],hv[e]+K);for(int o=0;o<K;o++)if(o!=k&&o!=l)g.push_back(z[e][o]);clause(g);}}
 for(int k=0;k<K;k++){for(int i=0;i<h;i++){V g{a[i][k]};for(int j=0;j<n;j++)if(!valid(30*i+j))g.push_back(b[j][k]);clause(g);}for(int j=0;j<n;j++){V g{b[j][k]};for(int i=0;i<h;i++)if(!valid(30*i+j))g.push_back(a[i][k]);clause(g);}for(unsigned u:{t,bm}){V g;for(int j=0;j<n;j++)if(!(u>>j&1))g.push_back(b[j][k]);clause(g);}for(int j=0;j<n;j++){V g;for(int l=0;l<n;l++)if(l!=j)g.push_back(b[l][k]);clause(g);}}
 for(int u=0;u<K;u++)for(int v=0;v<u;v++){V g;for(int i=0;i<h;i++)if(rr[i]<0)g.push_back(a[i][u]),g.push_back(a[i][v]);clause(g);for(int w=0;w<v;w++){V s;for(int j=0;j<n;j++)if(!((t|bm)>>j&1))s.push_back(b[j][u]),s.push_back(b[j][v]),s.push_back(b[j][w]);clause(s);}}
 for(size_t k=0;k<anc.size();k++)one(z[anc[k]][k]);for(int k=anc.size();k<K-1;k++){int w=0;for(int i=0;i<h;i++){int x=a[i][k],y=a[i][k+1],nw=++nv;if(w){triple(-w,-x,y);clause({-w,-x,-y,nw});clause({-w,x,y,nw});}else{binary(-x,y);triple(-x,-y,nw);triple(x,y,nw);}w=nw;}}
 for(auto q:P){int e=q[0],f=q[1];if(!valid(e)||!valid(f)||!valid(30*(e/30)+f%30)||!valid(30*(f/30)+e%30))continue;int fl=1<<(2*pick[e/30]+pick[f/30]);for(int k=0;k<K;k++){if(q[2]&fl)binary(-privv[e][k],-privv[f][k]);if(q[3]&fl)binary(-privv[e][k],-hv[f][k]),binary(-hv[e][k],-privv[f][k]);if(q[4]&fl)binary(-hv[e][k],-hv[f][k]);}}
 };emit();int v0=nv,c0=cnt;fw=fopen(av[3],"w");assert(fw);fprintf(fw,"p cnf %d %d\n",v0,c0);put=true;emit();assert(nv==v0&&cnt==c0);fclose(fw);cout<<"fixed true cap status "<<cap<<" vars "<<nv<<" clauses "<<cnt<<" anchor "<<anc.size()<<endl;}
