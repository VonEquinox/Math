// Every multihypergraph with prescribed vertex degrees and edge co-degree residues, pivot by pivot.
// Optional exact lift: the triangle equation recovers the pair graph modulo 3 up to one common shift;
// then nonnegative edge counts and the multiplicity of *each* low fourth-order atom are forced.
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
const int n=7;int em[7][7],am[128],vr[35],ie[21],je[21],elim[35][56],piv[20],freee;
int t[7],rawt[7],o[7],low[21],hi[21],used[21],c[35],R[35],s,B,h,d[7],pb[7],b[21],expected,origC;
long long nodes=0,nmult=0,nsy=0,ngraph=0,nquad=0,sam[5]={};bool found=false,alln=false;int level=3;
int mod(int x,int m){return (x%m+m)%m;}
void init(){int e=0,z=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){em[i][j]=em[j][i]=e;ie[e]=i;je[e++]=j;}for(int v=1;v<128;v++)if(__builtin_popcount((unsigned)v)==3){am[v]=z;vr[z++]=v;}assert(e==21&&z==35);
 for(int u=0;u<35;u++){for(int i=0;i<21;i++)elim[u][i]=((vr[u]>>ie[i]&1)&&(vr[u]>>je[i]&1));elim[u][21+u]=1;}
 int rr=0;for(int col=0;col<21;col++){int a=rr;for(;a<35;a++)if(elim[a][col])break;if(a==35){freee=col;continue;}for(int k=0;k<56;k++)swap(elim[a][k],elim[rr][k]);int f=elim[rr][col];for(int k=0;k<56;k++)elim[rr][k]=mod(elim[rr][k]*f,3);for(int j=0;j<35;j++)if(j!=rr){int x=elim[j][col];for(int k=0;k<56;k++)elim[j][k]=mod(elim[j][k]-x*elim[rr][k],3);}assert(rr<20);piv[rr++]=col;}assert(rr==20);
}
void candb(int id,int rem,int sd){if(found&&!alln)return;if(id==21){if(rem)return;int sums=0;for(int i=0;i<7;i++){int sing=d[i]-rawt[i]+pb[i];if(sing<0)return;sums+=sing;}if(sums!=s)return;ngraph++;if(level<3){found=true;return;}int qsum=0;for(int u=0;u<35;u++){int z=R[u];for(int j=0;j<35;j++)if(__builtin_popcount((unsigned)(vr[j]&vr[u]))>=2)z+=c[j];for(int e=0;e<21;e++)if((vr[u]>>ie[e]&1)&&(vr[u]>>je[e]&1))z-=b[e];if(z<0||z%6)return;qsum+=z/6;}if(qsum==h){nquad++;found=true;}return;}
 int i=ie[id],j=je[id];for(int u=0;3*u<=rem;u++){if(pb[i]+3*u>rawt[i]-d[i]+s||pb[j]+3*u>rawt[j]-d[j]+s)break;pb[i]+=3*u;pb[j]+=3*u;b[id]+=3*u;candb(id+1,rem-3*u,sd);b[id]-=3*u;pb[i]-=3*u;pb[j]-=3*u;}}
void full(){nmult++;int rhs[35]={};for(int j=0;j<35;j++){int z=0;for(int u=0;u<35;u++)z+=elim[j][21+u]*(R[u]+c[u]);rhs[j]=mod(z,3);if(j>=20&&rhs[j])return;}nsy++;if(level<2){found=true;return;}for(int shift=0;shift<3;shift++){int x[21]={};x[freee]=shift;for(int j=0;j<20;j++)x[piv[j]]=mod(rhs[j]-elim[j][freee]*shift,3);int sum=0;fill(pb,pb+7,0);for(int e=0;e<21;e++){b[e]=mod(x[e]+used[e],3);sum+=b[e];pb[ie[e]]+=b[e];pb[je[e]]+=b[e];}if(sum>B||(B-sum)%3)continue;bool ok=true;for(int i=0;i<7;i++)if(pb[i]>rawt[i]-d[i]+s)ok=false;if(ok)candb(0,B-sum,0);}}
void root(int k);
// The row for pivot i is a loopless multigraph on the remaining vertices. Choose successive stars in it.
void star(int k,int row,int target[7]){if(found&&!alln)return;while(row<7&&!target[row])row++;if(row==7){root(k+1);return;}int i=o[k],j=o[row],a=target[row];int avail=0;for(int y=row+1;y<7;y++)avail+=target[y];if(a>avail)return;
 auto go=[&](auto&&self,int y,int left)->void {if(found&&!alln)return;if(y==7){if(!left){int old=target[row];target[row]=0;star(k,row+1,target);target[row]=old;}return;}int l=o[y],ee=em[j][l],maxv=min({target[y],left,hi[ee]-used[ee]});int v=am[(1<<i)|(1<<j)|(1<<l)];for(int a=0;a<=maxv;a++){target[y]-=a;used[ee]+=a;c[v]+=a;self(self,y+1,left-a);c[v]-=a;used[ee]-=a;target[y]+=a;}};go(go,row+1,a);
}
void root(int k){if(found&&!alln)return;nodes++;if(k==7){full();return;}int i=o[k],tt=t[i];if(tt<0)return;int target[7]={},mn[7]={},mx[7]={},ll=0,hh=0;for(int y=k+1;y<7;y++){int j=o[y],e=em[i][j];int a=max(0,low[e]-used[e]),b=min({tt,t[j],hi[e]-used[e]});a+=mod(low[e]-used[e]-a,3);b-=mod(b-low[e]+used[e],3);if(a>b)return;mn[y]=a;mx[y]=b;ll+=a;hh+=b;}if(2*tt<ll||2*tt>hh||mod(2*tt-ll,3))return;
 auto go=[&](auto&&self,int y,int rem,int L,int H)->void{if(found&&!alln)return;if(rem<L||rem>H)return;if(y==7){if(!rem)star(k,k+1,target);return;}int j=o[y],e=em[i][j];for(int v=mn[y];v<=mx[y];v+=3){target[y]=v;t[j]-=v;used[e]+=v;self(self,y+1,rem-v,L-mn[y],H-mx[y]);t[j]+=v;used[e]-=v;}};go(go,k+1,2*tt,ll,hh);
}
int main(int ac,char**av){init();if(ac>1)level=atoi(av[1]);if(ac>2)alln=atoi(av[2]);int N;cin>>N;int rid;long long cnt=0,tot=0;for(int line=0;line<N;line++){cin>>rid>>s>>B>>h;for(int &a:d)cin>>a;for(int&a:R)cin>>a;for(int&a:t)cin>>a;copy(t,t+7,rawt);for(int&a:low)cin>>a;for(int&a:hi)cin>>a;assert(cin.good());iota(o,o+7,0);sort(o,o+7,[&](int i,int j){return t[i]==t[j]?i<j:t[i]<t[j];});found=false;root(0);cnt+=found;tot++;if(found)cout<<"PASSCO "<<line<<' '<<rid<<'\n';if((line+1)%2000==0)cerr<<"checked "<<line+1<<" / "<<N<<" yes "<<cnt<<" nodes "<<nodes<<" candidate designs "<<nmult<<" syndrome "<<nsy<<endl;}
 cout<<"SUMMARY "<<tot<<' '<<cnt<<" nodes "<<nodes<<" complete triple designs "<<nmult<<" valid syndrome "<<nsy<<" possible excess graphs "<<ngraph<<" complete fourth-moment lifts "<<nquad<<endl;
}
