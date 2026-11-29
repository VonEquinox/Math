#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>
using namespace std;using Arr=array<int,15>;using U=unsigned;int pc(U x){return __builtin_popcount(x);}int par(int x){return pc(x)%2;}
vector<int> E,s1,s3,pm;Arr B[15],iv[15];struct Row{U mask;Arr f4,f2,shift;int top;};struct O{int y1,y2;vector<int>v;};vector<O>odd;map<int,vector<Row>>low;vector<int>types,ng,es;int nd;long long nodes,after,tests,sol;FILE*out;
Arr line(const Arr&v){Arr h{};for(int i=0;i<15;i++){for(int j=0;j<15;j++)h[i]+=iv[i][j]*v[j];h[i]=(h[i]%3+3)%3;}return h;}
pair<int,int> pa(const Arr&v){int a=0,b=0;for(int i=0;i<15;i++){if(v[i]==1)a|=1<<i;if(v[i]==2)b|=1<<i;}return {a,b};}
void makeodd(int k,int b,vector<int>&y){if(k==es[0]+es[2]){Arr x{};for(int s:y)for(int i=0;i<15;i++)x[i]+=par(s&E[i]);auto [a,b]=pa(line(x));odd.push_back({a,b,y});return;}auto&v=k<es[0]?s1:s3;if(k==es[0])b=0;for(int i=b;i<(int)v.size();i++){y.push_back(v[i]);makeodd(k+1,i,y);y.pop_back();}}
void exact(Arr&x,const O&o,const vector<const Row*>&L){tests++;Arr c{};for(int i=0;i<15;i++){int w=7;for(auto q:L)w+=q->f4[i];for(int s:o.v)w-=1-2*par(s&(63^E[i]));for(int j=0;j<15;j++)w-=x[j]*(1-2*par(pm[j]&(63^E[i])));if(w<0||w%12)return;c[i]=w/12;}int sum=0;for(int z:c)sum+=z;if(sum!=nd)return;for(int i=0;i<15;i++){int w=7;for(auto q:L)w+=q->f2[i];for(int s:o.v)w-=1-2*par(s&E[i]);for(int j=0;j<15;j++){w-=x[j]*(1-2*par(pm[j]&E[i]));if(!(E[i]&E[j]))w+=4*c[j];}if(w%8)return;}
sol++;for(auto q:L)fprintf(out,"%u ",q->mask);fprintf(out,"|");for(int s:o.v)fprintf(out," %d",s);for(int j=0;j<15;j++)for(int it=0;it<x[j];it++)fprintf(out," %d",pm[j]);fprintf(out," |");for(int z:c)fprintf(out," %d",z);fprintf(out,"\n");}
void extra(int k,int start,Arr&x,const O&o,const vector<const Row*>&L){if(!k){exact(x,o,L);return;}for(int j=start;j<15;j++){x[j]+=3;extra(k-1,j,x,o,L);x[j]-=3;}}
void check(const vector<const Row*>&L){int t=7;Arr w{};for(auto q:L){t+=q->top;for(int i=0;i<15;i++)w[i]+=q->shift[i];}if(t!=es[1]-es[0]-es[2])return;auto [a,b]=pa(line(w));int f=(1<<15)-1,c=f^a^b;for(auto&o:odd){nodes++;int x=o.y1,y=o.y2,z=f^x^y;int u=(c&x)|(a&z)|(b&y),v=(c&y)|(b&z)|(a&x);int rem=es[1]-pc(u)-2*pc(v);if(rem<0||rem%3)continue;after++;Arr J{};for(int j=0;j<15;j++)J[j]=((u>>j)&1)+2*((v>>j)&1);extra(rem/3,0,J,o,L);}}
void dfs(int k,int j,vector<const Row*>&l){if(k==(int)types.size()){check(l);return;}if(!k||types[k]!=types[k-1])j=0;auto&vv=low[types[k]];for(int q=j;q<(int)vv.size();q++){l.push_back(&vv[q]);dfs(k+1,q,l);l.pop_back();}}
int main(int ac,char**av){int m;cin>>m;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){int t=1<<i|1<<j;E.push_back(t);pm.push_back(min(t,63^t));}for(int s=1;s<32;s++){int k=min(pc(s),6-pc(s));if(k==1)s1.push_back(s);if(k==3)s3.push_back(s);}int gg[15][30]={};for(int i=0;i<15;i++)for(int j=0;j<15;j++){gg[i][j]=par(E[i]&pm[j]);gg[i][15+j]=(i==j);}for(int j=0;j<15;j++){int q=j;while(!gg[q][j])q++;for(int k=0;k<30;k++)swap(gg[j][k],gg[q][k]);int a=gg[j][j];for(int k=0;k<30;k++)gg[j][k]=(gg[j][k]*a)%3;for(int i=0;i<15;i++)if(i!=j){int u=gg[i][j];for(int k=0;k<30;k++)gg[i][k]=(gg[i][k]-u*gg[j][k]+9)%3;}}for(int i=0;i<15;i++)for(int j=0;j<15;j++)iv[i][j]=gg[i][j+15];
for(int i=0;i<m;i++){int id;U b;cin>>id>>b;Row r{};r.mask=b;for(int s=1;s<32;s++)if(b>>s&1){r.top+=1-2*par(s);for(int j=0;j<15;j++){r.f2[j]+=1-2*par(s&E[j]);r.f4[j]+=1-2*par(s&(63^E[j]));}}for(int j=0;j<15;j++)r.shift[j]=(r.top-r.f4[j])/2;low[id].push_back(r);}int np;cin>>np;for(int q=0;q<np;q++){int o,k,ns;cin>>o;es.resize(3);for(auto&t:es)cin>>t;cin>>nd>>ns;types.resize(ns);for(auto&t:types)cin>>t;out=fopen((string(av[1])+"/p"+to_string(o)+".txt").c_str(),"w");nodes=after=tests=sol=0;vector<int>u;odd.clear();makeodd(0,0,u);vector<const Row*>z;dfs(0,0,z);fclose(out);cout<<o<<" "<<nodes<<" "<<after<<" "<<tests<<" "<<sol<<endl;}}
