#include <bits/stdc++.h>
using namespace std;using ll=long long;using L=__int128_t;
ll narrow(L a){assert(a<=LLONG_MAX&&a>=LLONG_MIN);return(ll)a;}
struct Q{ll a=0,b=0;auto operator<=>(const Q&)const=default;};
Q operator+(Q x,Q y){return{narrow((L)x.a+y.a),narrow((L)x.b+y.b)};}Q operator-(Q x,Q y){return{narrow((L)x.a-y.a),narrow((L)x.b-y.b)};}
Q operator*(Q x,Q y){return{narrow((L)x.a*y.a+(L)x.b*y.b),narrow((L)x.a*y.b+(L)x.b*y.a+(L)x.b*y.b)};}
int sg(Q x){L t=2*(L)x.a+x.b,b=x.b;if(!b)return(t>0)-(t<0);if(!t||(t>0)==(b>0))return b>0?1:-1;assert(t>-((L)1<<60)&&t<((L)1<<60)&&b>-((L)1<<60)&&b<((L)1<<60));L u=t*t-5*b*b;return((t>0)?1:-1)*(u>0?1:-1);}
using V=array<Q,3>;
V operator+(V x,V y){for(int i=0;i<3;i++)x[i]=x[i]+y[i];return x;}V operator-(V x,V y){for(int i=0;i<3;i++)x[i]=x[i]-y[i];return x;}
Q dot(V x,V y){Q z;for(int i=0;i<3;i++)z=z+x[i]*y[i];return z;}
V norm(V v){int i=0;for(;i<3;i++)if(v[i]!=Q{})break;if(i==3)return v;Q c{narrow((L)v[i].a+v[i].b),-v[i].b};ll d=0;for(Q& t:v){t=t*c;d=gcd(d,abs(t.a));d=gcd(d,abs(t.b));}if(v[i].a<0)d=-d;for(Q&t:v){t.a/=d;t.b/=d;}assert(v[i].b==0&&v[i].a>0);return v;}
V cross(V a,V b){V v;for(int i=0;i<3;i++){int j=(i+1)%3,k=(i+2)%3;v[i]=a[j]*b[k]-a[k]*b[j];}return norm(v);}
const V zero{};const V L0={Q{0},Q{1},Q{0}},L1={Q{0},Q{-1},Q{1}},L2={Q{1},Q{0},Q{-1}};
const array<V,3> tri={L0,L1,L2};
bool inside(V v,int t=1){if(v==zero||v[0].b||v[0].a<=0)return false;for(auto L:tri)if(sg(dot(L,v))<t)return false;return true;}
vector<V> segment(V l){if(find(tri.begin(),tri.end(),l)!=tri.end())return{};set<V> z;for(V f:tri){auto v=cross(l,f);if(inside(v,0))z.insert(v);}if(z.size()!=2)return{};auto a=*z.begin(),b=*z.rbegin();if(!inside(a+b))return{};return{a,b};}
struct R{V v;unsigned m;};vector<R> rows[32];unsigned zeros[32];map<V,pair<V,V>>active;map<V,vector<tuple<int,int,int>>>raw;int ord0;long long calls=0;map<pair<int,int>,long long> hist;
void point(V p,V e,int type){assert(inside(p,0));unsigned h[2][30]={};int parents[64],edges[64]={};iota(parents,parents+64,0);auto ft=[&](auto&& ft,int a)->int{return parents[a]==a?a:parents[a]=ft(ft,parents[a]);};map<unsigned,int>id[2];int cc=0;nothing:;
 for(int j=0;j<30;j++){Q u{},u1{},v{},v1{};unsigned mi=0,ma=0;bool first=true;for(auto r:rows[j]){Q x=dot(r.v,p),x1=dot(r.v,e);int a=first?-1:sg(x-u),b=first?1:sg(x-v);if(!a)a=sg(x1-u1);if(!b)b=sg(x1-v1);if(a<0)mi=r.m,u=x,u1=x1;else if(!a)mi|=r.m;if(b>0)ma=r.m,v=x,v1=x1;else if(!b)ma|=r.m;first=false;}for(int s=0;s<2;s++){unsigned f=zeros[j]|(s?ma:mi),z=0;for(int k=0;k<30;k++)if(!(zeros[k]&~f))z|=1u<<k;h[s][j]=z;if(!id[s].count(z))id[s][z]=cc++;}}
 for(int s=0;s<2;s++){unsigned own=0;for(auto [z,i]:id[s]){assert(!(z&own));own|=z;}assert(own==((1u<<30)-1));}
 set<pair<int,int>>uniq;for(int j=0;j<30;j++){int a=id[0][h[0][j]],b=id[1][h[1][j]];assert(uniq.insert({a,b}).second);parents[ft(ft,a)]=ft(ft,b);}
 int num[64]={};for(int i=0;i<cc;i++)num[ft(ft,i)]++;for(auto[a,b]:uniq)edges[ft(ft,a)]++;int w=0;for(int i=0;i<cc;i++)w+=min(num[i],edges[i]);hist[{type,w}]++;calls++;
 if(w<=22){cout<<"W "<<type<<" "<<w;for(auto v:p)cout<<" "<<v.a<<" "<<v.b;cout<<" |";for(auto v:e)cout<<" "<<v.a<<" "<<v.b;cout<<" "<<id[0].size()<<" "<<id[1].size()<<"\n";}
}
int main(){int id,o,b[4];cin>>id>>o;for(int &i:b)cin>>i;for(int j=0;j<30;j++){int n;cin>>n>>zeros[j];for(int k=0;k<n;k++){R r;cin>>r.m;for(auto &v:r.v)cin>>v.a>>v.b;rows[j].push_back(r);}for(int i=0;i<n;i++)for(int k=0;k<i;k++){V u=norm(rows[j][i].v-rows[j][k].v);raw[u].emplace_back(j,i,k);}}assert(cin);int segment_count=0;
 for(auto& [l,G]:raw){auto st=segment(l);if(st.empty())continue;segment_count++;bool yes=false;for(auto[j,i,k]:G){for(int s:{-1,1}){V u=st[0],v=st[1];bool ok=true;for(auto rr:rows[j]){auto d=rr.v-rows[j][i].v;int a=sg(dot(d,u))*s,b=sg(dot(d,v))*s;if(a<0&&b<0){ok=false;break;}if(a<0)u=cross(l,d);if(b<0)v=cross(l,d);}if(ok&&inside(u+v)){yes=true;break;}}if(yes)break;}if(yes)active[l]={st[0],st[1]};}
 cerr<<"parameters "<<id<<" raw lines "<<raw.size()<<" triangle-internal "<<segment_count<<" true envelope wall supporting lines "<<active.size()<<endl;
 set<V> vertices;for(auto [l,S]:active){set<V> z{S.first,S.second};for(auto [q,v]:active)if(q!=l){V it=cross(l,q);if(inside(it,0))z.insert(it);}vector<V> pts(z.begin(),z.end());bool byX=(l[2]!=Q{});int k=byX?1:2;
 sort(pts.begin(),pts.end(),[&](V a,V b){return sg(a[k]*b[0]-b[k]*a[0])<0;});for(auto P:pts)if(inside(P))vertices.insert(P);
 for(int i=1;i<(int)pts.size();i++){auto p=pts[i-1]+pts[i];assert(inside(p));point(p,zero,1);V e={Q{},l[1],l[2]};assert(sg(dot(l,e))>0);point(p,e,2);point(p,zero-e,2);}
 }
 for(auto p:vertices)point(p,zero,0);if(active.empty())point({Q{3},Q{1},Q{2}},zero,2);
 for(V sd:tri){set<V>edge;for(V tl:tri){V x=cross(sd,tl);if(inside(x,0))edge.insert(x);}for(auto&pr:raw){auto x=cross(sd,pr.first);if(inside(x,0))edge.insert(x);}vector<V>el(edge.begin(),edge.end());int k=sd[2]==Q{}?2:1;sort(el.begin(),el.end(),[&](V a,V b){return sg(a[k]*b[0]-b[k]*a[0])<0;});for(V p:el)point(p,zero,3);for(int i=1;i<(int)el.size();i++)point(el[i-1]+el[i],zero,4);}cout<<"PASS independent original H3 physical full real rank-five balanced chart "<<id<<" orbit "<<o<<" interior vertices "<<vertices.size()<<" all genuine supporting lines "<<active.size()<<" evaluated "<<calls<<" hist";for(auto [r,n]:hist)cout<<" "<<r.first<<":"<<r.second<<":"<<n;cout<<endl;
}
