#define main original_envelope_probe
#include "polar_fourlevel_real.cpp"
#undef main
using PV=vector<V>;
using V30=array<Q,32>;
V30 slack[30];
V30 normal30(V30 v){int i=0;while(i<32&&v[i]==Q{})i++;assert(i<32);Q c{narrow((L)v[i].a+v[i].b),-v[i].b};ll g=0;for(Q &z:v){z=z*c;g=gcd(g,abs(z.a));g=gcd(g,abs(z.b));}if(v[i].a<0)g=-g;for(auto&z:v)z.a/=g,z.b/=g;return v;}
int truewidth(V p){assert(inside(p,0));map<V30,int> ids[2];int cnt=0;pair<int,int>G[30];for(int j=0;j<30;j++){Q val[32]={};Q mi{},ma{};bool f=true;for(auto r:rows[j]){Q t=dot(r.v,p);if(f||sg(t-mi)<0)mi=t;if(f||sg(t-ma)>0)ma=t;f=false;for(unsigned a=r.m;a;a&=a-1)val[__builtin_ctz(a)]=t;}for(int f=0;f<2;f++){V30 v;for(int i=0;i<32;i++){v[i]=(f?ma-val[i]:val[i]-mi)*slack[j][i];assert(sg(v[i])>=0);}v=normal30(v);if(!ids[f].count(v))ids[f][v]=cnt++;(f?G[j].second:G[j].first)=ids[f][v];}}
 int a[64],n[64]={},m[64]={};iota(a,a+64,0);auto rt=[&](int i){while(a[i]!=i)i=a[i];return i;};set<pair<int,int>>E;for(auto[x,y]:G)a[rt(x)]=rt(y),E.insert({x,y});assert(E.size()==30);for(int i=0;i<cnt;i++)n[rt(i)]++;for(auto [x,y]:E)m[rt(x)]++;int w=0;for(int i=0;i<cnt;i++)w+=min(n[i],m[i]);return w;}
map<pair<V,V>,V>cachep;V it(V a,V b){a=norm(a);b=norm(b);if(b<a)swap(a,b);auto z=cachep.find({a,b});if(z!=cachep.end())return z->second;return cachep[{a,b}]=cross(a,b);}
PV cut(const PV& P,V l,int side){PV out;for(int i=0;i<(int)P.size();i++){V a=P[i],b=P[(i+1)%P.size()];int s=sg(dot(l,a))*side,t=sg(dot(l,b))*side;if(s>=0)out.push_back(a);if(s*t<0)out.push_back(it(cross(a,b),l));}assert(out.size()>=3);return out;}
int main(int ac,char**av){assert(ac==2);ifstream S(av[1]);for(auto&r:slack)for(Q&v:r)S>>v.a>>v.b;assert(S);int co,o,b[4];cin>>co>>o;for(int&i:b)cin>>i;for(int j=0;j<30;j++){int n;cin>>n>>zeros[j];for(int i=0;i<n;i++){R r;cin>>r.m;for(Q&x:r.v)cin>>x.a>>x.b;rows[j].push_back(r);}}assert(cin);set<V> walls;
 for(int j=0;j<30;j++)for(auto r:rows[j])for(int st:{-1,1}){PV C(tri.begin(),tri.end());for(auto s:rows[j])if(s.v!=r.v)C.push_back(st>0?s.v-r.v:r.v-s.v);set<V>pts;
  for(int k=0;k<(int)C.size();k++)for(int q=0;q<k;q++){V v=it(C[k],C[q]);if(!inside(v,0))continue;bool ok=true;for(auto t:C)if(sg(dot(t,v))<0){ok=false;break;}if(ok)pts.insert(v);}
  for(int k=3;k<(int)C.size();k++){V w=zero;for(V v:pts)if(sg(dot(C[k],v))==0)w=w+v;if(w!=zero&&inside(w))walls.insert(norm(C[k]));}
 }cerr<<"physical class "<<co<<" exact feasible closed polygon face enumeration ACTIVES "<<walls.size()<<endl;
 V a={Q{1},Q{0},Q{0}},b0={Q{1},Q{0},Q{1}},c0={Q{1},Q{1},Q{1}};vector<PV>ps={{a,b0,c0}};for(V L0:walls){vector<PV>n;for(auto &g:ps){int mn=0,mx=0;for(V v:g){int s=sg(dot(v,L0));mn=min(mn,s);mx=max(mx,s);}if(mn<0&&mx>0){n.push_back(cut(g,L0,-1));n.push_back(cut(g,L0,1));}else n.push_back(g);}ps.swap(n);}
 set<V> vv;set<pair<V,V>>ee;map<pair<int,int>,int>H;for(auto&g:ps){V s=zero;for(int i=0;i<(int)g.size();i++){V a=g[i],b=g[(i+1)%g.size()];s=s+a;if(inside(a))vv.insert(a);if(inside(a+b)){if(b<a)swap(a,b);ee.insert({a,b});}}assert(inside(s));H[{2,truewidth(s)}]++;}for(V p:vv)H[{0,truewidth(p)}]++;for(auto[p,q]:ee)H[{1,truewidth(p+q)}]++;
 for(V side:tri){set<V>edge;for(V k:tri){V p=cross(k,side);if(inside(p,0))edge.insert(p);}for(int j=0;j<30;j++)for(auto r:rows[j])for(auto s:rows[j])if(r.v!=s.v){V p=cross(r.v-s.v,side);if(inside(p,0))edge.insert(p);}PV z(edge.begin(),edge.end());int k=side[2]==Q{}?2:1;sort(z.begin(),z.end(),[&](V a,V b){return sg(a[k]*b[0]-b[k]*a[0])<0;});for(V p:z)H[{3,truewidth(p)}]++;for(int i=1;i<(int)z.size();i++)H[{4,truewidth(z[i-1]+z[i])}]++;}int minw=30;cout<<"PASS ORIGINAL full projective slope true-vector convex real decomposition "<<co<<" size "<<o<<" faces interior "<<vv.size()<<" "<<ee.size()<<" "<<ps.size()<<" spectrum";for(auto [k,n]:H){cout<<" "<<k.first<<":"<<k.second<<":"<<n;minw=min(minw,k.second);}cout<<" MIN "<<minw<<endl;
}
