// Independent nonnegative seven-shape enumeration from three RAW layer hit counts.
// No derived 4a+3w+... or pair-budget identity is used. For each distinct request,
// group by row count and singleton total and certify exact full (a,w,c,e,B,C) projections.
#include <bits/stdc++.h>
using namespace std;using A=array<int,7>;using T=array<int,6>;using Q=array<int,6>;
const A single={6,5,5,4,4,3,2},pairhits={0,5,0,8,4,9,10};
int tri[7];vector<T> tab[28][100];int a[7];void gen(int i,int left,int r,int S,int P,int C){
 if(i==6){S+=left*single[i];P+=left*pairhits[i];C+=left*tri[i];if(S>=55&&S<=79&&P>=156&&P<=260&&C>=310&&C<=410)tab[r][S].push_back({a[0],a[1],a[2],a[4],P,C});return;}
 for(int j=0;j<=left;j++){a[i]=j;gen(i+1,left-j,r,S+j*single[i],P+j*pairhits[i],C+j*tri[i]);}}
int main(int ac,char**av){assert(ac==3);const vector<vector<int>>v={{5},{4,1},{3,2},{3,1,1},{2,2,1},{2,1,1,1},{1,1,1,1,1}};for(int type=0;type<7;type++){int hit[4]={};for(int s=1;s<128;s++){int k=__builtin_popcount((unsigned)s);if(k>3)continue;int y=0;for(int j=0;j<7;j++)if(s>>j&1)y+=1-(j<v[type].size()?v[type][j]:0);hit[k]+=y==1;}assert(hit[1]==single[type]&&hit[2]==pairhits[type]);tri[type]=hit[3];}
 for(int r=25;r<=27;r++){gen(0,r,r,0,0,0);for(auto&l:tab[r]){sort(l.begin(),l.end());l.erase(unique(l.begin(),l.end()),l.end());}}
 ifstream f(av[1]);ofstream o(av[2]);Q q;int N=0;while(f>>q[0]>>q[1]>>q[2]>>q[3]>>q[4]>>q[5]){auto[r,S,P,C,F,R]=q;assert(r>=25&&r<=27&&S>=55&&S<=79&&P>=156&&P+R/2<=260&&C>=310&&C+R<=410);
 set<T>g;for(auto t:tab[r][S]){int b=t[4]-P,c=t[5]-C;if(b<0||c<0||2*b+c!=R||4*t[0]+3*t[1]>F)continue;t[4]=b;t[5]=c;g.insert(t);}o<<N++<<' '<<g.size()<<'\n';for(auto t:g){for(int z:t)o<<z<<' ';o<<'\n';}}
}
