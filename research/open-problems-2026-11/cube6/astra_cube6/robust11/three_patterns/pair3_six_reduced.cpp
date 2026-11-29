#include <bits/stdc++.h>
using namespace std;using M4=array<array<int,4>,4>;int det(M4 a){array<int,4>p={0,1,2,3};int r=0;do{int t=1;for(int j=0;j<4;j++){t*=a[j][p[j]];for(int k=0;k<j;k++)if(p[k]>p[j])t=-t;}r+=t;}while(next_permutation(p.begin(),p.end()));return r;}
struct Hit{int d,m;array<int,4>c;};map<int,Hit>P;int good[32768], src[32768];struct R{int d;array<int,4>x,y;};vector<R>R0;array<int,2>roots[6]={{-1,0},{-1,1},{0,-1},{0,1},{1,-1},{1,0}}; M4 identity{};
int main(){
 int bases=0,maps=0;for(int a=1;a<=15;a++)for(int b=a+1;b<=15;b++)for(int c=b+1;c<=15;c++)for(int d=c+1;d<=15;d++){
 array<int,4>V={a,b,c,d};M4 X;for(int i=0;i<4;i++)for(int j=0;j<4;j++)X[i][j]=(V[i]>>j)&1;int D=det(X);if(!D)continue;bases++;M4 adj{};for(int i=0;i<4;i++)for(int j=0;j<4;j++){M4 M=X;for(int t=0;t<4;t++)M[t][i]=(t==j);adj[i][j]=det(M);}
 array<array<int,4>,16>L{};for(int s=1;s<16;s++)for(int j=0;j<4;j++)for(int i=0;i<4;i++)if(s>>i&1)L[s][j]+=adj[i][j];
 Hit h{};h.d=D;for(int i=0;i<4;i++)h.c[i]=accumulate(adj[i].begin(),adj[i].end(),0);for(int s=1;s<16;s++)if(accumulate(L[s].begin(),L[s].end(),0)==D)h.m|=1<<(s-1);P[h.m]=h;
 for(int v0=0;v0<1;v0++)for(int v1=0;v1<6;v1++)for(int v2=0;v2<6;v2++)for(int v3=0;v3<6;v3++){
  // GL2 automorphisms of the hexagonal A2 roots act transitively; freely arrange first root as (-1,0).
  int z[4]={v0,v1,v2,v3},jmask=0;maps++;for(int s=1;s<16;s++){int u=0,v=0;for(int j=0;j<4;j++){u+=L[s][j]*roots[z[j]][0];v+=L[s][j]*roots[z[j]][1];}if(max({abs(u),abs(v),abs(u+v)})==abs(D)&&(u==0||v==0||u+v==0))jmask|=1<<(s-1);}
  if(!good[jmask]){R r{};r.d=D;for(int i=0;i<4;i++)for(int j=0;j<4;j++){r.x[i]+=adj[i][j]*roots[z[j]][0];r.y[i]+=adj[i][j]*roots[z[j]][1];}good[jmask]=1;src[jmask]=R0.size();R0.push_back(r);}
 }}
 int nmap=count(good,good+32768,1);for(int i=0;i<15;i++)for(int m=0;m<32768;m++)if((m&(1<<i))==0&&good[m|1<<i]&&!good[m])good[m]=1,src[m]=src[m|1<<i];vector<Hit>C;for(auto &[m,r]:P){bool maximal=true;for(auto&[p,h]:P)if(p!=m&&(m&p)==m){maximal=false;break;}if(maximal)C.push_back(r);}sort(C.begin(),C.end(),[](auto a,auto b){return __builtin_popcount((unsigned)a.m)>__builtin_popcount((unsigned)b.m);});
 cout<<"independent bases "<<bases<<" initial maps (first root fixed) "<<maps<<" original masks "<<nmap<<" maximal real traces "<<C.size()<<" total native traces spanned "<<P.size()<<endl;
 const int F=32767,n=C.size();long long all=0,valid=0;vector<int>chosen;auto go=[&](auto&&self,int st,int one,int two,int three)->bool{if(chosen.size()==5){all++;if(two!=F)return false;valid++;int tight=F^three;if(!good[tight])return false;cout<<"YES positive "<<valid<<" tight "<<tight<<" maskcount "<<__builtin_popcount((unsigned)tight)<<"\n";for(int i:chosen){cout<<"P "<<C[i].d;for(int a:C[i].c)cout<<" "<<a;cout<<"\n";}auto r=R0[src[tight]];cout<<"B "<<r.d;for(int a:r.x)cout<<" "<<a;for(int a:r.y)cout<<" "<<a;cout<<endl;return true;}
 if(chosen.size()==4&&(one!=F||__builtin_popcount((unsigned)(F^two))>8))return false;
 for(int j=st;j<n;j++){int m=C[j].m;chosen.push_back(j);if(self(self,j,one|m,two|(one&m),three|(two&m)))return true;chosen.pop_back();}return false;};bool any=go(go,0,0,0,0);cout<<"visited terminal "<<all<<" true five two-covers "<<valid<<" FOUND "<<any<<endl;
}
