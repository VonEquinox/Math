// Free rational edge potentials conditioned on a FIXED LABELLED ternary root or an exact physical W, not on a precomputed global signed catalogue.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <functional>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>
using namespace std;using Z=array<int,35>;using S=array<signed char,35>;using Q=array<int,7>;
int id[7][7][7],tri[35][3],xx[7][7],L,E,K,mode,kb,buf[12],cap;vector<int>t5;Z W{},base{},B{};array<bool,35>locked{};set<S>found;vector<array<unsigned char,35>> G;long long seeds=0,negstyles=0,joined=0;string name;
void emit(){assert(accumulate(B.begin(),B.end(),0)==L);joined++;S v;bool first=true;for(auto&g:G){S w{};for(int i=0;i<35;i++)w[i]=B[g[i]];if(first||w<v){v=w;first=false;}}found.insert(v);}
void ext(int n,int fuel);
void grow(int n,int j,int fuel){
 if(j==n){if(n==6){if(!fuel)emit();}else ext(6,fuel);return;}
 int cell[7],z[7],sm=0,lo=0,hi=fuel;cell[0]=id[0][j][n];z[0]=0;const int w=base[cell[0]];
 for(int i=0;i<j;i++){cell[i]=id[i][j][n];int dv=xx[i][j]-xx[0][j]+xx[i][n]-xx[0][n];if(dv%6)return;int add=w+(dv/6)-base[cell[i]];if(add%3)return;z[i]=add/3;sm+=z[i];lo=max(lo,-z[i]);if(locked[cell[i]]){lo=max(lo,-z[i]);hi=min(hi,-z[i]);}}
 if(sm>fuel&&lo==0)return;int left=fuel-sm;if(left<j*lo)return;hi=min(hi,left/j);if(n==6&&j==5){if(left%j)return;lo=max(lo,left/j);}
 for(int v=lo;v<=hi;v++){for(int i=0;i<j;i++){int a=v+z[i];assert(a>=0&&(!locked[cell[i]]||a==0));B[cell[i]]=base[cell[i]]+3*a;}
 xx[j][n]=xx[n][j]=6*(w+3*v)-xx[0][j]-xx[0][n];grow(n,j+1,left-j*v);}
}
void ext(int n,int fuel){
 int u=id[0][1][n],v=id[0][2][n],w=id[1][2][n];for(int i=0;i<=(locked[u]?0:fuel);i++){int A=B[u]=base[u]+3*i;for(int j=0;j<=(locked[v]?0:fuel-i);j++){int BB=B[v]=base[v]+3*j;for(int a=0;a<=(locked[w]?0:fuel-i-j);a++){int C=B[w]=base[w]+3*a;int x=6*(A+BB-C)-xx[0][1]-xx[0][2]+xx[1][2];if(x%2)continue;xx[0][n]=xx[n][0]=x/2;xx[1][n]=xx[n][1]=6*A-xx[0][1]-x/2;xx[2][n]=xx[n][2]=6*BB-xx[0][2]-x/2;grow(n,3,fuel-i-j-a);}}}
}
void first(int pos,int fuel){if(pos==10){seeds++;int dt[5]{},ct[5][5]{},su=0;for(int t:t5){su+=B[t];for(int i:tri[t])dt[i]+=B[t];for(int i:tri[t])for(int j:tri[t])if(i<j)ct[i][j]+=B[t];}for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)xx[i][j]=xx[j][i]=6*ct[i][j]-3*(dt[i]+dt[j])+2*su;
 ext(5,fuel);return;}
 int t=t5[pos];for(int v=0;v<=(locked[t]?0:fuel);v++){B[t]=base[t]+3*v;first(pos+1,fuel-v);}
}
void runneg(int m,int rem){int add=L-accumulate(base.begin(),base.end(),0);if(add>=0&&add%3==0){negstyles++;first(0,add/3);}
 for(int t=m;t<35&&rem;t++)for(int g=1;g<=max(rem*2,rem+1);g++){int v=W[t]-3*g;if(!mode){if(v>=0)continue;int debt=(1-v)/2;if(debt>rem)break;locked[t]=true;base[t]=v;runneg(t+1,rem-debt);base[t]=W[t];locked[t]=false;}
 else {if(g>W[t]||g>rem)break;locked[t]=true;base[t]=v;runneg(t+1,rem-g);base[t]=W[t];locked[t]=false;}}
}
int main(int argc,char**argv){assert(argc>=4);K=atoi(argv[1]);L=atoi(argv[2]);E=atoi(argv[3]);mode=argc>4?atoi(argv[4]):0;assert(E<=7&&L<60);int t=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int k=j+1;k<7;k++){tri[t][0]=i;tri[t][1]=j;tri[t][2]=k;int x[]={i,j,k};do{id[x[0]][x[1]][x[2]]=t;}while(next_permutation(x,x+3));if(k<5)t5.push_back(t);t++;}assert(t5.size()==10);assert(cin>>name);for(int&i:W){cin>>i;assert(mode?i>=0:i>=0&&i<=2);}base=W;
 Q perm{0,1,2,3,4,5,6};do{array<unsigned char,35>g;bool ok=true;for(int i=0;i<35;i++){auto&u=tri[i];g[i]=id[perm[u[0]]][perm[u[1]]][perm[u[2]]];if(W[g[i]]!=W[i]){ok=false;break;}}if(ok)G.push_back(g);}while(next_permutation(perm.begin(),perm.end()));assert(!G.empty());
 runneg(0,E);for(const auto&s:found){cout<<"potential";for(auto w:s)cout<<' '<<(int)w;cout<<'\n';}cout<<"SUMMARY "<<K<<' '<<L<<' '<<E<<" exact-conditioned "<<name<<" modes "<<mode<<" nonnegative-seeds "<<seeds<<" styles "<<negstyles<<" raw-found "<<joined<<" stabilizer "<<G.size()<<" integralB "<<found.size()<<endl;
}
