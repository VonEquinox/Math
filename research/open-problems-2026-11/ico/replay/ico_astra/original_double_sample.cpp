#define main polar_old
#include "polar_fourlevel_real.cpp"
#undef main
using ZZ=array<Q,5>;Q d5(ZZ a,ZZ b){Q u{};for(int j=0;j<5;j++)u=u+a[j]*b[j];return u;}
struct R5{unsigned m;ZZ v;};
vector<ZZ>df;vector<unsigned>zero5;vector<vector<R5>>rr;map<int,int>hh;int mi=30,n0;
void load5(){int k;cin>>k;df.resize(k);for(auto&r:df)for(auto&x:r)cin>>x.a>>x.b;cin>>n0;assert(n0==26);zero5.resize(n0);rr.resize(n0);for(int j=0;j<n0;j++){int n;cin>>zero5[j]>>n;while(n--){R5 t;cin>>t.m;for(auto&x:t.v)cin>>x.a>>x.b;rr[j].push_back(t);}}assert(cin);}
void eval5(ZZ b){for(auto&v:df)if(d5(b,v)==Q{})return;map<unsigned,int>id[2];int n=0,e[26][2];for(int j=0;j<n0;j++){Q a{},c{};unsigned l=0,h=0;bool st=1;for(auto&r:rr[j]){Q u=d5(b,r.v);int s=st?-1:sg(u-a),t=st?1:sg(u-c);if(s<0)l=r.m,a=u;else if(s==0)l|=r.m;if(t>0)h=r.m,c=u;else if(!t)h|=r.m;st=0;}assert(sg(c-a)>0);for(int s=0;s<2;s++){unsigned m=zero5[j]|(s?h:l),mask=0;for(int i=0;i<n0;i++)if(!(zero5[i]&~m))mask|=1u<<i;auto&c=id[s];if(!c.count(mask))c[mask]=n++;e[j][s]=c[mask];}}
 int p[52],v0[52]{},e0[52]{};iota(p,p+52,0);auto rt=[&](int j){while(j!=p[j])j=p[j];return j;};set<pair<int,int>>E;for(auto&r:e){p[rt(r[0])]=rt(r[1]);E.emplace(r[0],r[1]);}assert(E.size()==26);for(int j=0;j<n;j++)v0[rt(j)]++;for(auto[a,c]:E)e0[rt(a)]++;int x=4;for(int j=0;j<n;j++)x+=min(v0[j],e0[j]);hh[x]++;if(x<mi||x<=18){mi=min(mi,x);cout<<"witness "<<x;for(auto t:b)cout<<" "<<t.a<<" "<<t.b;cout<<" "<<id[0].size()<<" "<<id[1].size()<<endl;}}
#ifndef ORIGINAL_FIVE_LIB
int main(int ac,char**av){assert(ac==2);int w=atoi(av[1]);load5();ZZ b{};auto rec=[&](auto&&rec,int j)->void{if(j==5){ll g=0;int i=0;for(auto x:b)g=gcd(g,abs(x.a)),g=gcd(g,abs(x.b));while(i<5&&b[i]==Q{})i++;if(g==1&&i<5&&sg(b[i])>0)eval5(b);return;}for(int a=-w;a<=w;a++)for(int c=(j>=3?-1:0);c<=(j>=3?1:0);c++)b[j]={a,c},rec(rec,j+1);};rec(rec,0);cout<<"PASS sampled exact golden slopes only (NOT completeness) min "<<mi<<" hist";for(auto [k,z]:hh)cout<<" "<<k<<":"<<z;cout<<endl;}

#endif
