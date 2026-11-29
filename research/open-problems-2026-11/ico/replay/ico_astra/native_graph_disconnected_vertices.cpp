// Integer determinants, all solutions in Q(phi) by two simultaneous Cramer
// coefficients. Small native dimensions; __int128 for intermediate products
// with explicit bounds. No floats, sign comparisons invert exactly here.
#include <array>
#include <fstream>
#include <iostream>
#include <set>
#include <cassert>
#include <vector>
#include <map>
#include <algorithm>
using namespace std;using I=__int128;using Z=long long;using U=unsigned long long;int n,d,tag[35],sel[8];Z B[35][8],a[35],b[35];struct ValuePhi{Z a,b,d;};ValuePhi low[35],hi[35];bool first; map<U,vector<ValuePhi>>vecs;Z scl[35];set<U>out;long long crit=0,valid=0;
Z det(vector<vector<Z>>m){int n=m.size();if(!n)return 1;I prev=1;int s=1;for(int j=0;j+1<n;j++){int k=j;while(k<n&&m[k][j]==0)k++;if(k==n)return 0;if(k!=j){swap(m[k],m[j]);s*=-1;}I p=m[j][j];for(int k=j+1;k<n;k++)for(int l=j+1;l<n;l++){I t=I(m[k][l])*p-I(m[k][j])*m[j][l];assert(t%prev==0);t/=prev;assert(t>=-(I(1)<<56)&&t<=(I(1)<<56));m[k][l]=Z(t);}prev=p;}return s*m.back().back();}
int sg(I x,I y){if(!y)return(x>0)-(x<0);if(!x||(x>0)==(y>0))return(y>0)-(y<0);I c=2*x+y;if(!c||((c>0)==(y>0)))return(y>0)-(y<0);assert(c<(I(1)<<56)&&c>-(I(1)<<56)&&y<(I(1)<<55)&&y>-(I(1)<<55));I z=c*c-5*y*y;assert(z!=0);return z>0?((c>0)-(c<0)):((y>0)-(y<0));}
void run(){vector<vector<Z>>m(d,vector<Z>(d));for(int j=0;j<d;j++)for(int l=0;l<d;l++)m[j][l]=B[sel[j]][l];Z w=det(m);if(!w)return;crit++;Z V[7]{},W[7]{};for(int i=0;i<d;i++){auto q=m;for(int j=0;j<d;j++)q[j][i]=-a[sel[j]];V[i]=det(q);for(int j=0;j<d;j++)q[j][i]=-b[sel[j]];W[i]=det(q);}
 U s=0;ValuePhi val[35];for(int i=0;i<n;i++){I v=I(a[i])*w,t=I(b[i])*w;for(int j=0;j<d;j++){v+=I(B[i][j])*V[j];t+=I(B[i][j])*W[j];}int z=sg(v,t)*(w>0?1:-1);if(z<0)return;if(z)s|=U(1)<<tag[i];I dw=I(w)*scl[i];if(dw<0)v=-v,t=-t,dw=-dw;assert(dw>0&&dw<(I(1)<<55)&&v<(I(1)<<56)&&v>-(I(1)<<56)&&t<(I(1)<<56)&&t>-(I(1)<<56));val[i]={Z(v),Z(t),Z(dw)};}
 for(int i=0;i<n;i++){ValuePhi x=val[i];auto cmp=[x](ValuePhi y){return sg(I(x.a)*y.d-I(y.a)*x.d,I(x.b)*y.d-I(y.b)*x.d);};if(first||cmp(low[i])<0)low[i]=x;if(first||cmp(hi[i])>0)hi[i]=x;}first=false;out.insert(s);if(!vecs.count(s))vecs[s]=vector<ValuePhi>(val,val+n);valid++;}
void rec(int k,int left){if(k==d)return run();for(int i=left;i<=n-d+k;i++){sel[k]=i;rec(k+1,i+1);}}
int main(int ac,char**av){ifstream f(av[1]);ofstream g(av[2]),vv(av[3]);int k,m;f>>k>>m;assert(k==30&&m<=63);for(int z=0;z<30;z++){int j;f>>j>>n>>d;assert(f&&j==z&&d<=6);for(int i=0;i<n;i++){f>>tag[i]>>scl[i]>>a[i]>>b[i];for(int l=0;l<d;l++)f>>B[i][l];}out.clear();vecs.clear();crit=valid=0;first=true;rec(0,0);assert(!out.empty());U common=(U(1)<<m)-1;for(auto x:out)common&=x;cout<<j<<" dim "<<d<<" independent zero sets "<<crit<<" feasible "<<valid<<" different vertices "<<out.size()<<" forced primitive coordinates "<<__builtin_popcountll(common)<<endl;g<<j<<" "<<out.size()<<" "<<common;for(U x:out)g<<" "<<x;g<<"\n";vv<<z<<" "<<vecs.size()<<"\n";for(auto&pp:vecs){auto&v=pp.second;vv<<pp.first<<" "<<n;for(int i=0;i<n;i++)vv<<" "<<tag[i]<<" "<<v[i].a<<" "<<v[i].b<<" "<<v[i].d;vv<<"\n";}g<<n;for(int i=0;i<n;i++)g<<" "<<tag[i]<<" "<<low[i].a<<" "<<low[i].b<<" "<<low[i].d<<" "<<hi[i].a<<" "<<hi[i].b<<" "<<hi[i].d;g<<"\n";}}
