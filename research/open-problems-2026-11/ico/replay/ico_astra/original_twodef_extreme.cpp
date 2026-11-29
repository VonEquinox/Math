#define main older_two_d_wall_scan
#include "polar_fourlevel_real.cpp"
#undef main
using U4=array<Q,4>;
Q dot4(U4 a,U4 b){Q s;for(int i=0;i<4;i++)s=s+a[i]*b[i];return s;}
Q det(Q a,Q b,Q c,Q d,Q e,Q f,Q g,Q h,Q i){return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);}
U4 ray(U4 a,U4 b,U4 c){U4 v;for(int i=0;i<4;i++){int j=(i+1)%4,k=(i+2)%4,l=(i+3)%4;v[i]=det(a[j],a[k],a[l],b[j],b[k],b[l],c[j],c[k],c[l]);if(i%2)v[i]=Q{}-v[i];}if(v[3]==Q{})return{};Q z{narrow((L)v[3].a+v[3].b),-v[3].b};ll g=0;for(Q&x:v)x=x*z,g=gcd(g,abs(x.a)),g=gcd(g,abs(x.b));if(v[3].a<0)g=-g;for(Q&x:v)x.a/=g,x.b/=g;assert(v[3].a>0&&v[3].b==0&&dot4(a,v)==Q{}&&dot4(b,v)==Q{}&&dot4(c,v)==Q{});return v;}
struct Raw4{unsigned m;U4 v;};
int main(){int n,t;cin>>n;vector<U4> W(n);for(auto &r:W)for(Q &x:r)cin>>x.a>>x.b;cin>>t;assert(t==28);vector<unsigned> Z(t);vector<vector<Raw4>> RR(t);for(int i=0;i<t;i++){int m;cin>>Z[i]>>m;for(int j=0;j<m;j++){Raw4 r;cin>>r.m;for(Q&x:r.v)cin>>x.a>>x.b;RR[i].push_back(r);}}assert(cin);set<U4>directions;for(int i=0;i<n;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++){auto v=ray(W[i],W[j],W[k]);if(v[3]!=Q{})directions.insert(v);}cerr<<"distinct triple-intersection candidate true normalized defect-one directions "<<directions.size()<<endl;
 map<int,int>hist;int minimum=30;for(auto b:directions){map<unsigned,int>id[2];int n=0,e[28][2];for(int j=0;j<t;j++){Q mi{},ma{};unsigned m1=0,m2=0;bool st=true;for(auto r:RR[j]){Q x=dot4(r.v,b);int lo=st?-1:sg(x-mi),hi=st?1:sg(x-ma);if(lo<0)mi=x,m1=r.m;else if(!lo)m1|=r.m;if(hi>0)ma=x,m2=r.m;else if(!hi)m2|=r.m;st=false;}assert(sg(ma-mi)>0);for(int s=0;s<2;s++){unsigned m=(s?m2:m1)|Z[j],a=0;for(int k=0;k<t;k++)if(!(Z[k]&~m))a|=1u<<k;if(!id[s].count(a))id[s][a]=n++;e[j][s]=id[s][a];}}
 int p[56],v0[56]={},e0[56]={};iota(p,p+56,0);auto root=[&](int j){while(j!=p[j])j=p[j];return j;};set<pair<int,int>>E;for(auto&r:e)p[root(r[0])]=root(r[1]),E.emplace(r[0],r[1]);assert(E.size()==28);for(int i=0;i<n;i++)v0[root(i)]++;for(auto[a,c]:E)e0[root(a)]++;int w=2;for(int i=0;i<n;i++)w+=min(v0[i],e0[i]);hist[w]++;minimum=min(minimum,w);if(w<=22){cout<<"test "<<w;for(Q x:b)cout<<" "<<x.a<<" "<<x.b;cout<<" "<<id[0].size()<<" "<<id[1].size()<<endl;}}
 cout<<"PASS direct global extremal signed face-cone rays of native genuinely two-antipode-defect four-sectional model, minimum "<<minimum<<" hist";for(auto [w,c]:hist)cout<<" "<<w<<":"<<c;cout<<endl;}
