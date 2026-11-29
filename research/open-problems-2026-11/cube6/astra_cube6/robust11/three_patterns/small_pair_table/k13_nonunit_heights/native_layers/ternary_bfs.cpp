#include <bits/stdc++.h>
using namespace std;int tt[35][3][243];int main(int ac,char**av){assert(ac==3);ifstream in(av[1]);int Z[15][35];for(auto&v:Z)for(auto&j:v){in>>j;assert(in&&0<=j&&j<=2);}const int R=243,M=R*R*R;for(int j=0;j<35;j++)for(int q=0;q<3;q++)for(int x=0;x<R;x++){int out=0,xx=x,p=1;for(int i=0;i<5;i++){out+=p*((xx%3+Z[5*q+i][j])%3);xx/=3;p*=3;}tt[j][q][x]=out*(q==0?1:q==1?243:243*243);}
vector<unsigned char>d(M,255);vector<int>queue;queue.reserve(M);queue.push_back(0);d[0]=0;array<long long,40>counts{};counts[0]=1;
for(size_t i=0;i<queue.size();i++){int x=queue[i],c=d[x]+1,l=x%R,r=x/R%R,t=x/(R*R);for(int j=0;j<35;j++){int v=tt[j][0][l]+tt[j][1][r]+tt[j][2][t];if(d[v]==255){assert(c<40);d[v]=c;queue.push_back(v);counts[c]++;}}}
assert(queue.size()==M);ofstream o(av[2],ios::binary);o.write((char*)d.data(),d.size());for(int i=0;i<40;i++)if(counts[i])cout<<i<<' '<<counts[i]<<'\n';cout<<"PASS "<<M<<" directed syndrome states, 35 single-triple increments."<<endl;}
