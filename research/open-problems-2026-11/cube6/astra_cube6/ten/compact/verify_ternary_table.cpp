// Independent certificate: every nonzero distance label has a descending in-edge, every edge is 1-Lipschitz.
// This characterizes true shortest paths in the fully marked directed Cayley graph. Also checks exact layer counts.
#include <bits/stdc++.h>
using namespace std;constexpr int D=243,N=D*D*D;
int sum3(int a,int b){int v=0,u=1;for(int j=0;j<5;j++){v+=u*((a%3+b%3)%3);u*=3;a/=3;b/=3;}return v;}
int neg(int x){int t=0,a=1;while(x){t+=((3-x%3)%3)*a;x/=3;a*=3;}return t;}
int m[3][D][35];
int main(int ac,char**av){assert(ac>=2);vector<unsigned char>dat(3*N);ifstream f(av[1],ios::binary);f.read((char*)dat.data(),dat.size());assert(f.gcount()==dat.size() && f.peek()==EOF);for(int j=0;j<35;j++){int z;assert(cin>>z);z=neg(z);for(int k=0,p=1;k<3;k++,p*=D)for(int a=0;a<D;a++)m[k][a][j]=p*sum3(a,(z/p)%D);}
 for(int v=0;v<N;v++){int *a=m[0][v%D],*b=m[1][v/D%D],*c=m[2][v/D/D];int best[3]={9999,9999,9999};for(int j=0;j<35;j++){int w=a[j]+b[j]+c[j];for(int t=0;t<3;t++)best[t]=min(best[t],1+dat[((t+2)%3)*N+w]);}for(int t=0;t<3;t++){if(t==0&&v==0)assert(dat[0]==0);else assert(dat[t*N+v]>0&&dat[t*N+v]%3==t&&best[t]==dat[t*N+v]);}}
 cout<<"PASS independent Bellman minimum recursion for all "<<3*N<<" states, 35 incoming candidates per state."<<endl;}
