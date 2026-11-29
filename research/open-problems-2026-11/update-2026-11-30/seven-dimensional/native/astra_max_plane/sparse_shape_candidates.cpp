// CANDIDATE construction only. Bounded/sampled shape families, never prove a lower bound from this input!
#include<bits/stdc++.h>
using namespace std;int N,r;double C[301][301];set<vector<int>>U;
void go(vector<int>&a,int s,int last,int depth){if(s>=r-2)U.insert(a);if(a.size()>=depth)return;for(int j=last;j+s<=N-2;j++){a.push_back(j);go(a,s+j,j,depth);a.pop_back();}}
void add(vector<int>v){int h=accumulate(v.begin(),v.end(),0);if(h>=r-2&&h<=N-2){sort(v.begin(),v.end());U.insert(v);}}
void emit(const vector<int>&q){int h=accumulate(q.begin(),q.end(),0),z=N-2-h,p=2+h-q.size(),m=N/2;map<pair<int,int>,double>M{{{0,0},1}};for(int v:q){auto S=M;for(auto& [ij,c]:S)if(ij.first+v<=m-1)M[{ij.first+v,ij.second+1}]+=c;}vector<double>w(m);for(auto&[ij,c]:M){int a=ij.first,b=ij.second;double weight=c*C[p][1+a-b];for(int t=1+a;t<=min(m,1+a+z);t++)w[t-1]+=weight*C[z][t-1-a];}int l=q.size();fwrite(&l,4,1,stdout);fwrite(q.data(),4,l,stdout);for(int i=0;i<m;i++)w[i]/=C[N][i+1];fwrite(w.data(),8,m,stdout);}
int main(int ac,char**av){N=atoi(av[1]);r=atoi(av[2]);int depth=atoi(av[3]);assert(N<300);for(int i=0;i<=N;i++){C[i][i]=C[i][0]=1;for(int j=1;j<i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];}vector<int>v;go(v,0,2,depth);
 for(int d=2;d<=N-2;d++)for(int j=2;j*d<=N-2;j++){vector<int>v(j,d);add(v);for(int x=1;x<j;x++){v[x-1]=d+1;add(v);}for(int h=2;h<=N-2-j*d;h++){vector<int>v(j,d);v.push_back(h);add(v);}}
 for(int x=2;x<=8;x++)for(int y=x+1;y<=14;y++)for(int i=1;i*x<=N-2;i++)for(int j=1;i*x+j*y<=N-2;j++){vector<int>u(i,x);u.insert(u.end(),j,y);add(u);}
 for(auto&q:U)emit(q);cerr<<"cand "<<N<<" "<<U.size()<<"\n";}
