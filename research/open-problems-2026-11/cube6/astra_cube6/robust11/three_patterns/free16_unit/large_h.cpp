#include<bits/stdc++.h>
using namespace std;using H=array<int,7>;int h,p,t,A,co[2],stat[10][10],valid;long long marks,nw; H u; vector<int>E,T;void go(int m,int n,int ix,int z){if(m){for(int i=ix;i<E.size();i++){int S=E[i];for(int j=0;j<7;j++)u[j]-=S>>j&1;go(m-1,n,m==1?0:i,z);for(int j=0;j<7;j++)u[j]+=S>>j&1;}return;}if(n){for(int i=ix;i<T.size();i++){int S=T[i];for(int j=0;j<7;j++)u[j]+=S>>j&1;go(0,n-1,i,z+((S&3)==3));for(int j=0;j<7;j++)u[j]-=S>>j&1;}return;}marks++;
 for(int a=0;a<=min((3*h-z)/4,(36-h-p)/6);a++){int sum=0;for(int j=0;j<7;j++){int rg=(j<2?h:32-h)-p+t-4*a;int smallest=((3*(rg-2*u[j]))%5+5)%5;sum+=smallest;}if(sum>a||(a-sum)%5)continue;
 bool ok=false;for(int w=0;w<15;w++)for(int c=0;c<15;c++)for(int e=0;e<15;e++)if(6*a+2*w+7*c+4*e==36-h-p&&4*a+3*w+3*c+2*e<=34&&4*a+3*w+z<=3*h)ok=true;
 if(ok){stat[a][p]++;nw++;}}
}
int main(int ac,char**av){h=atoi(av[1]);assert(h>=6&&h<=10);for(int x=1;x<128;x++){if(__builtin_popcount((unsigned)x)==2&&x!=3)E.push_back(x);if(__builtin_popcount((unsigned)x)==3)T.push_back(x);}for(p=0;2*p<=20-2*h;p++){t=20-2*h-2*p;go(p,t,0,0);}cout<<"k16 h="<<h<<" multisets "<<marks<<" allowed mod5,aggregate,gamma "<<nw<<endl;for(int a=0;a<10;a++)for(int b=0;b<10;b++)if(stat[a][b])cout<<a<<' '<<b<<' '<<stat[a][b]<<endl;}
