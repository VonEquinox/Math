// Exact split of one of six projective labels of a native five-dimensional 25-plane base.
// Pair the 32 off-flat points antipodally, choose unoriented levels, then decide 25 binary signs.
// Each missing degree of freedom is a real level; levels producing an empty off-trace can be
// replaced by a nonempty level of the same plane family, so our level list suffices for >= queries.
#include <bits/stdc++.h>
using namespace std;using R=array<int,16>;using B=array<int,6>;struct Sh{int h,k,loss;R a,d;};
struct Plane{B b;vector<Sh> s;};vector<Plane> v;R w,avail[26],oriavail[26],sum0{},win,delta{};array<int,25> chosen,hs;int g,Rmax;long long nodes,normrows,opp,sigs;bool sat;
int z32(int i){return __builtin_popcount((unsigned)i);}void out(){vector<array<int,7>> C;array<int,7>cut{};cut[g]=cut[6]=1;C.emplace_back(cut);C.emplace_back(cut);
 for(int j=0;j<25;j++){array<int,7> c{};for(int i=0;i<6;i++)c[i]=1-v[j].b[i];c[6]=1-hs[j];c[g]-=c[6];C.emplace_back(c);}
 int d=0;for(int s=0;s<64;s++){int f=0;for(auto&c:C){int t=0;for(int i=0;i<6;i++)if(s>>i&1)t+=c[i];f+=(t==1);}if(s)d+=max(0,11-f);else assert(f==0);}assert(d==2);cout<<"TRUE 27 actual planes deficit "<<d<<" coefficients";for(auto &c:C){cout<<" ;";for(int z:c)cout<<' '<<z;}cout<<endl;sat=true;}
void signs(int j){if(sat)return;++sigs;for(int i=0;i<16;i++)if(abs(delta[i])>win[i]+oriavail[j][i])return;if(j==25){out();return;}auto s=v[j].s[chosen[j]];
 for(int q=0;q<=(s.h!=s.k);q++){hs[j]=q?s.k:s.h;int x=q?-1:1;for(int i=0;i<16;i++)delta[i]+=x*s.d[i];signs(j+1);for(int i=0;i<16;i++)delta[i]-=x*s.d[i];if(sat)return;}}
void go(int j,int budget){if(sat)return;++nodes;for(int i=0;i<16;i++)if(sum0[i]+avail[j][i]<18)return;if(j==25){normrows++;for(int i=0;i<16;i++){win[i]=sum0[i]-18;oriavail[25][i]=0;delta[i]=0;for(int k=24;k>=0;k--)oriavail[k][i]=oriavail[k+1][i]+abs(v[k].s[chosen[k]].d[i]);}signs(0);return;}
 int first=j&&v[j].b==v[j-1].b?chosen[j-1]:0;
 for(int z=first;z<(int)v[j].s.size();z++){auto&s=v[j].s[z];if(s.loss>budget)continue;chosen[j]=z;for(int i=0;i<16;i++)sum0[i]+=s.a[i];go(j+1,budget-s.loss);for(int i=0;i<16;i++)sum0[i]-=s.a[i];if(sat)return;}}
void solve(vector<B> base,int id){sort(base.begin(),base.end());for(g=0;g<6;g++){
 v.clear();Rmax=0;nodes=normrows=sigs=0; vector<int>idx;for(int i=0;i<6;i++)if(i!=g)idx.push_back(i);for(int st=0;st<16;st++){int t=min(1+z32(st),6-z32(st));w[st]=t==1?10:t==2?2:1;Rmax-=18*w[st];}
 for(auto b:base){int F[32];for(int s=0;s<32;s++){int t=0;for(int i=0;i<5;i++)if(s>>i&1)t+=1-b[idx[i]];F[s]=t;}int k=1+b[g];set<int>hs0(F,F+32);Plane V{b,{}};int mx=0;
  for(int h:hs0){if(2*h>k)continue;Sh s{h,k-h};int wt=0;for(int i=0;i<16;i++){assert(F[i]+F[31^i]==k);int u=F[i]==h,t=F[31^i]==h;s.a[i]=u+t;s.d[i]=u-t;wt+=w[i]*s.a[i];}mx=max(mx,wt);s.loss=wt;V.s.push_back(s);}
  for(auto&s:V.s)s.loss=mx-s.loss;Rmax+=mx;v.push_back(V);}
 // Hardest inequalities first: rows with a single affordable shell are permuted only as whole families for exact duplicate symmetry.
 stable_sort(v.begin(),v.end(),[&](const Plane&a,const Plane&b){auto key=[&](const Plane&c){int n=0;for(auto&s:c.s)n+=s.loss<=Rmax;return make_tuple(n,c.b);};return key(a)<key(b);});
 for(int i=0;i<16;i++){avail[25][i]=sum0[i]=0;for(int j=24;j>=0;j--){int mx=0;for(auto&s:v[j].s)if(s.loss<=Rmax)mx=max(mx,s.a[i]);avail[j][i]=avail[j+1][i]+mx;}}
 if(Rmax>=0)go(0,Rmax);cout<<"base "<<id<<" split "<<g<<" weighted surplus "<<Rmax<<" shell nodes "<<nodes<<" admissible shells "<<normrows<<" orientation nodes "<<sigs<<" verdict "<<(sat?"SAT":"EXHAUSTED")<<endl;if(sat)return;
 }}
int main(int ac,char**av){vector<B>B0(25);int id=0;while(cin>>B0[0][0]){for(int j=1;j<6;j++)cin>>B0[0][j];for(int j=1;j<25;j++)for(int&i:B0[j])cin>>i;for(auto b:B0)assert(accumulate(b.begin(),b.end(),0)==4);solve(B0,id++);if(sat)return 0;}cout<<"COMPLETE 5D bases "<<id<<" all label splits "<<6*id<<" no actual lift"<<endl;}
