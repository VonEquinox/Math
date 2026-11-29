// A genuine cut-constrained factorization always satisfies this finite model;
// SAT on this relaxation is not evidence for a real NMF. Fiber supports are
// not fixed across columns — at least one exact basic support can be contained
// in each column's union of used primitive ray indices.
#include "cadical.hpp"
#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <cassert>
using namespace std;using Q=long long;using D=__int128;using B=unsigned long long;struct V{Q a,b,d;};V X[68][30],Y[68][30];int n,f,rr[68][11],cc[30][11],z[68][30][11],anyz[68][30],privv[68][30][11],nextv=0;B rays[40];CaDiCaL::Solver s;int fresh(){return ++nextv;}void add(vector<int>c){for(int x:c)s.add(x);s.add(0);}int sg(D a,D b){if(!b)return(a>0)-(a<0);if(!a||(a>0)==(b>0))return(b>0)-(b<0);D t=2*a+b;if(!t||(t>0)==(b>0))return(b>0)-(b<0);assert(t<((D)1<<60)&&t>-((D)1<<60)&&b<((D)1<<59)&&b>-((D)1<<59));return t*t-5*b*b>0?((t>0)-(t<0)):((b>0)-(b<0));}bool pos(V u){return sg(u.a,u.b)>0;}
int phi_greater(V u,V v,V e,V f){D a=(D(u.a)*v.a+D(u.b)*v.b)*e.d*f.d-(D(e.a)*f.a+D(e.b)*f.b)*u.d*v.d;D b=(D(u.a)*v.b+D(u.b)*v.a+D(u.b)*v.b)*e.d*f.d-(D(e.a)*f.b+D(e.b)*f.a+D(e.b)*f.b)*u.d*v.d;return sg(a,b)>0;}
int main(int ac,char**av){ifstream in(av[1]);in>>n;f=32+n;s.set("quiet",1);s.limit("conflicts",atoi(av[2]));for(int i=0;i<n;i++)in>>rays[i];for(int i=0;i<f;i++)for(int j=0;j<30;j++)in>>X[i][j].a>>X[i][j].b>>X[i][j].d>>Y[i][j].a>>Y[i][j].b>>Y[i][j].d;
 for(int i=0;i<f;i++)for(int&v:rr[i])v=fresh();for(auto&r:cc)for(int&v:r)v=fresh();
 for(int i=0;i<32;i++)for(int k=0;k<11;k++){vector<int>a={-rr[i][k]};for(int r=0;r<n;r++)if(rays[r]>>i&1){a.push_back(rr[32+r][k]);add({-rr[32+r][k],rr[i][k]});}add(a);}
 vector<pair<int,int>>dem;
 for(int i=0;i<f;i++)for(int j=0;j<30;j++){bool require=pos(X[i][j]),p=pos(Y[i][j]);if(!p){for(int k=0;k<11;k++)add({-rr[i][k],-cc[j][k]});continue;}int g=anyz[i][j]=fresh();vector<int>a={-g};if(require){add({g});dem.push_back({i,j});}
 for(int k=0;k<11;k++){int u=z[i][j][k]=fresh();add({-u,rr[i][k]});add({-u,cc[j][k]});add({-rr[i][k],-cc[j][k],u});a.push_back(u);add({-u,g});}add(a);
 if(require)for(int k=0;k<11;k++){int t=privv[i][j][k]=fresh();vector<int>e={t,-z[i][j][k]};for(int l=0;l<11;l++)if(l!=k)e.push_back(z[i][j][l]);add(e);}}
 int h;in>>h;for(int k=0;k<h;k++){int i,j;in>>i>>j;add({rr[i][k]});add({cc[j][k]});}
 for(int j=0;j<30;j++){int jj,d;B common;in>>jj>>d>>common;assert(jj==j);vector<int>sel;for(int a=0;a<d;a++){B u;in>>u;int b=fresh();sel.push_back(b);for(int i=0;i<n;i++)if(u>>i&1){assert(anyz[32+i][j]);add({-b,anyz[32+i][j]});}}add(sel);}
 vector<pair<int,int>>pairs;for(auto [i,j]:dem)for(auto [a,b]:dem)if(i<a&&j!=b&&pos(Y[i][b])&&pos(Y[a][j])&&phi_greater(X[i][j],X[a][b],Y[i][b],Y[a][j]))pairs.push_back({30*i+j,30*a+b});long long ct=pairs.size();
 // Original no-single lower after every one-row / one-column puncture implies
 // at least two actual contributors to each original row and column.
 for(int i=0;i<32;i++)for(int k=0;k<11;k++){vector<int>v;for(int r=0;r<11;r++)if(r!=k)v.push_back(rr[i][r]);add(v);}
 for(int j=0;j<30;j++)for(int k=0;k<11;k++){vector<int>v;for(int r=0;r<11;r++)if(r!=k)v.push_back(cc[j][r]);add(v);}
 cout<<"exact augmented native-ray interval pairs "<<ct<<" mandatory cells "<<dem.size()<<" CNF vars "<<nextv<<endl;vector<char>added(pairs.size());for(int it=0;it<40;it++){s.limit("conflicts",atoi(av[2]));int result=s.solve();if(result!=10){cout<<"ITER "<<it<<" RESULT "<<result<<(result==20?" UNSAT SUBSET":" OPEN LIMIT")<<endl;break;}int own[68*30];fill(own,own+68*30,-1);for(auto [i,j]:dem){unsigned hit=0;for(int k=0;k<11;k++)if(s.val(rr[i][k])>0&&s.val(cc[j][k])>0)hit|=1u<<k;assert(hit);if((hit&(hit-1))==0)own[30*i+j]=__builtin_ctz(hit);}
 int bad=0;for(int p=0;p<int(added.size());p++){auto [x,y]=pairs[p];if(own[x]<0||own[x]!=own[y])continue;assert(!added[p]);added[p]=1;for(int k=0;k<11;k++)add({-privv[x/30][x%30][k],-privv[y/30][y%30][k]});bad++;}
 cout<<"ITER "<<it<<" newly violated strict private pairs "<<bad<<endl;if(!bad){cout<<"SAT RELAX not a true NMF"<<endl;break;}}
}
