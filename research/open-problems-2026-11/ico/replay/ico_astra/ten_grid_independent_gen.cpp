// Reverse-order enumerator: first every total weak ordinate order (including all possible adjacent ties), without using prechosen horizontal pairs. Every x-column multiplicity and all signs of singleton columns are included. Only then select necessary ordinary positive collinear triples. Independent from graph-first Python enumeration.
#include<bits/stdc++.h>
using namespace std;using U=uint32_t;using A=array<int8_t,120>;int idx[10][10][10];long long trial[5]={};set<A>out[5];
int sign0(int x){return(x>0)-(x<0);}int det(array<int,3>a,array<int,3>b,array<int,3>c){return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);}
int main(int ac,char**av){assert(ac==3);int da=atoi(av[1]),nx=8-da;string dest=av[2];int nb=0;for(int a=0;a<10;a++)for(int b=a+1;b<10;b++)for(int c=b+1;c<10;c++)idx[a][b][c]=nb++;assert(nb==120);
 for(int rep=0;rep<(1<<nx);rep++)if(__builtin_popcount(rep)==da){int X[8],sg[8],k=0,sm=0;vector<pair<int,int>>Ap;for(int i=0;i<nx;i++){X[k++]=i;if(rep>>i&1){X[k]=i;Ap.push_back({k-1,k});k++;}else sm|=1<<(k-1);}assert(k==8);for(int ss=sm;;ss=(ss-1)&sm){for(int i=0;i<8;i++)sg[i]=ss>>i&1?-1:1;for(auto[a,b]:Ap)sg[b]=-1;
 array<int,8>perm{0,1,2,3,4,5,6,7};do{int pos[8];for(int i=0;i<8;i++)pos[perm[i]]=i;bool ordered=true;for(auto[a,b]:Ap)if(pos[a]>=pos[b])ordered=false;if(!ordered)continue;
 for(int ties=0;ties<128;ties++){if(ties&(ties<<1))continue;int de=__builtin_popcount(ties);if(de>4||da==3&&de<2)continue;vector<pair<int,int>>H;int Y[8];Y[perm[0]]=0;bool good=true;
 for(int i=0;i<7;i++){int a=perm[i],b=perm[i+1];bool eq=(ties>>i&1);Y[b]=Y[a]+!eq;if(eq){if(X[a]>=X[b]||sg[a]!=1||sg[b]!=-1){good=false;break;}H.push_back({a,b});}}if(!good)continue;trial[de]++;
 vector<int>cnd;for(int a=0;a<8;a++)for(int b=a+1;b<8;b++)for(int c=b+1;c<8;c++)if(X[a]<X[b]&&X[b]<X[c]&&sg[a]==sg[c]&&sg[a]!=sg[b]&&(Y[b]-Y[a])*(Y[c]-Y[b])>0)cnd.push_back((1<<a)|(1<<b)|(1<<c));int need=8-da-de;if(cnd.size()<need)continue;vector<int>T;A base;bool built=false;
 auto emit=[&](){if(da==3){for(int i=0;i<8;i++)if(sm>>i&1){int a=0;for(auto[x,y]:H)a+=i==x||i==y;for(int m:T)a+=m>>i&1;if(a>de)return;}}
 if(!built){array<int,3>G[10];G[0]={0,1,0};G[1]={1,0,0};int sig[10]={1,1};for(int i=0;i<8;i++)G[i+2]={X[i],Y[i],1},sig[i+2]=sg[i];int z=0;for(int a=0;a<10;a++)for(int b=a+1;b<10;b++)for(int c=b+1;c<10;c++){bool unknown=a>=2&&X[a-2]<X[b-2]&&X[b-2]<X[c-2]&&(Y[b-2]-Y[a-2])*(Y[c-2]-Y[b-2])>0;base[z++]=unknown?9:sign0(det(G[a],G[b],G[c]))*sig[a]*sig[b]*sig[c];}built=true;}
 A w=base;for(int m:T){int a=__builtin_ctz(m);m&=m-1;int b=__builtin_ctz(m);m&=m-1;int c=__builtin_ctz(m);assert(w[idx[a+2][b+2][c+2]]==9);w[idx[a+2][b+2][c+2]]=0;}assert(count(w.begin(),w.end(),0)==8);out[de].insert(w);};
 auto choose=[&](auto&&fn,int st,int nr)->void{if(!nr){emit();return;}for(int i=st;i+nr<=cnd.size();i++){bool ok=true;for(int p:T)if(__builtin_popcount(p&cnd[i])>=2)ok=false;if(!ok)continue;T.push_back(cnd[i]);fn(fn,i+1,nr-1);T.pop_back();}};choose(choose,0,need);
 }}while(next_permutation(perm.begin(),perm.end()));if(!ss)break;}}
 for(int de=0;de<=4;de++){ofstream f(dest+"/indraw_a"+to_string(da)+"_e"+to_string(de)+".dat");int i=0;for(auto&r:out[de]){f<<i++;for(auto v:r)f<<" "<<int(v);f<<"\n";}cout<<"A/E/degrees "<<da<<" "<<de<<" legal sorted grid-sign orders "<<trial[de]<<" admissible distinct bracket templates "<<out[de].size()<<endl;}
}
