// Necessary joint source capacity, without assuming either source pair is a mirror. All literal finite & ideal poles are enumerated independently up to genuine physical symmetry; a partial context mate may be interior. A true paired point has its actual particular mate in the pencil, not one freely chosen vertex in the corresponding cap.
#include<bits/stdc++.h>
using namespace std;using U=uint32_t;const U ALL=(1u<<30)-1;int pc(U x){return __builtin_popcount(x);}int ct(U x){return __builtin_ctz(x);}struct Pole{int key,d,ideal;U cap[2];int mate[30];};struct Case{int a,b,pol,sq,orb;};struct Source{int id,obs[3],N,nsh;array<int,8>cnt;vector<int>ok;};struct Mot{U mask;int e,f,s;bool operator<(const Mot&m)const{return tie(mask,e,f,s)<tie(m.mask,m.e,m.f,m.s);}};struct Price{U T;int a,b,eta,e,f,s,rhs;array<int8_t,8>co;};int main(int ac,char**av){
 assert(ac==6);ifstream ge(av[1]),hg(av[2]),sp(av[3]);ofstream oo(av[4]),pr(av[5]);int L,ncase;ge>>L>>ncase;vector<Pole>P(L);vector<Case>C(ncase);for(auto&q:P){ge>>q.key>>q.d>>q.ideal>>q.cap[0]>>q.cap[1];for(int&i:q.mate)ge>>i;}
 for(auto&q:C)ge>>q.a>>q.b>>q.pol>>q.sq>>q.orb;int n;hg>>n;assert(n==15);vector<U>H;for(int i=0;i<n;i++){U x,y;hg>>x>>y;H.push_back(ALL^x);H.push_back(ALL^y);for(int j=0,u;j<30;j++)hg>>u;}
 vector<Source>A;int id;while(sp>>id){Source x{};x.id=id;for(int&t:x.cnt)sp>>t;assert(id==(int)A.size());int h=0,N=0;for(int j=0;j<8;j++){N+=(1<<pc(j%4))*x.cnt[j];if(j<4)h+=(1<<pc(j%4))*x.cnt[j];}auto&v=x.cnt;for(int i=0;i<2;i++){int s=v[1<<i]+2*v[3],m=s+v[(1<<i)+4]+2*v[7];x.obs[i]=max(m-N+30,s-h+10);assert(x.obs[i]>=3);}x.obs[2]=max({0,v[3]+v[7]-N+30,v[3]-h+10});x.N=N;x.nsh=h;A.push_back(x);}
 long long surf=0,lit=0,all=0,checks=0,wins=0;int ctr=0;for(auto&q:C){auto&p=P[q.a],&r=P[q.b];int cfg=ctr++;int deg[3]={p.d,r.d,q.sq};bool bad=0;for(U h:H){int missing=!(h&p.cap[0])+!(h&p.cap[1])+!(h&r.cap[0])+!(h&r.cap[1]);if(missing>=2)bad=1;}
 vector<int>active;for(auto&x:A)if(!bad&&x.obs[0]<=deg[0]&&x.obs[1]<=deg[1]&&x.obs[2]<=deg[2])active.push_back(x.id);
 if(active.empty())continue;surface:
 vector<vector<Mot>>M(4);
 for(int j=0;j<4;j++){int k=1<<pc(j);vector<pair<int,int>>each;for(int a=0;a<((j&1)?2:1);a++)for(int b=0;b<((j&2)?2:1);b++)each.emplace_back((j&1)?a:-1,(j&2)?b:-1);assert(k==each.size());vector<U>dom;for(auto[a,b]:each)dom.push_back((a<0?ALL:p.cap[a])&(b<0?ALL:r.cap[b]));
 int g[4];set<Mot>z;auto visit=[&](auto&&go,int i,U used,int ne,int nf)->void{if(i==k){z.insert({used,ne,nf,j==3&&pc(used)==4});return;}g[i]=-1;go(go,i+1,used,ne,nf);U can=dom[i]&~used;int se=0,sf=0;
 for(int a=0;a<i;a++)if(g[a]>=0){bool u=each[a].first!=each[i].first,v=each[a].second!=each[i].second;if(u+v!=1)continue;int w=(u?p:r).mate[g[a]];can&=w<0?0u:(1u<<w);se+=u;sf+=v;}
 for(U x=can;x;x&=x-1){g[i]=ct(x);go(go,i+1,used|(1u<<g[i]),ne+se,nf+sf);}};visit(visit,0,0,0,0);M[j].assign(z.begin(),z.end());surf+=M[j].size();}
 set<U>tests{0,ALL};auto put=[&](U x){tests.insert(x);tests.insert(ALL^x);};for(U h:H)put(h);U at[9]={};for(int i=0;i<30;i++){int a=(p.cap[0]>>i&1)?1:(p.cap[1]>>i&1)?2:0,b=(r.cap[0]>>i&1)?1:(r.cap[1]>>i&1)?2:0;at[a+3*b]|=1u<<i;}for(int i=0;i<9;i++){put(at[i]);for(int j=0;j<i;j++)put(at[i]|at[j]);}for(U x:p.cap)for(U y:r.cap){put(x);put(y);put(x|y);put(x&y);}
 vector<Price>prices;set<vector<int>>uniq;auto issue=[&](U T,int a,int b,int eta,int e,int f,int s){int rhs=pc(T)*a+(30-pc(T))*b-20*eta;
 Price y{T,a,b,eta,e,f,s,rhs};vector<int>v={rhs,e,f,s};for(int k=0;k<8;k++){int mx=0;for(auto&w:M[k%4]){int z=(a-b)*pc(w.mask&T)+(b-eta*(k>=4))*pc(w.mask)+e*w.e+f*w.f+s*w.s;mx=max(mx,z);}y.co[k]=mx;v.push_back(mx);}if(uniq.insert(v).second)prices.push_back(y);};
 for(U T:tests)for(int e:{0,1,2})for(auto[a,b]:{pair{1,0},{1,-1},{2,0},{2,1},{3,1},{3,-1},{1,1}})if(a*pc(T)+b*(30-pc(T))>20*e)issue(T,a,b,e,0,0,0);
 for(int e=-2;e<=2;e++)for(int f=-2;f<=2;f++)for(int s=-3;s<=3;s++)if(e||f||s)for(int E:{0,1})issue(ALL,1,1,E,e,f,s);
 for(U T:{p.cap[0]|r.cap[0],p.cap[0]|r.cap[1],p.cap[1]|r.cap[0],p.cap[1]|r.cap[1]})for(int e:{-1,0,1})for(int f:{-1,0,1})if(e||f)for(int E:{0,1})issue(T,2,1,E,e,f,0);
 for(int i:active){auto&x=A[i];bool ruled=0;all++;for(auto&v:prices){int rhs=v.rhs,gs[]={v.e,v.f,v.s};for(int j=0;j<3;j++)rhs+=gs[j]*(gs[j]>=0?x.obs[j]:deg[j]);if(rhs<=0)continue;int cap=inner_product(x.cnt.begin(),x.cnt.end(),v.co.begin(),0);checks++;
  if(rhs>cap){pr<<i<<" "<<cfg<<" "<<v.T<<" "<<v.a<<" "<<v.b<<" "<<v.eta<<" "<<v.e<<" "<<v.f<<" "<<v.s<<" "<<rhs<<" "<<cap<<"\n";ruled=1;lit++;break;}}
 if(!ruled)x.ok.push_back(cfg),wins++;}
 if(ctr%70==0)cout<<"physical configurations "<<ctr<<" / "<<ncase<<" joint cuts "<<lit<<" relaxed size "<<wins<<endl;}
 int exc=0;for(auto&x:A){exc+=x.ok.empty();oo<<x.id<<" "<<x.ok.size();for(int v:x.ok)oo<<" "<<v;oo<<"\n";}
 cout<<"PASS full exterior-two-source-pair screen "<<A.size()<<" profiles, "<<ncase<<" physical ordered center orbits; "<<exc<<" profiles ruled; "<<surf<<" possible local orbit supports; surviving elementary geometric requirements "<<all<<"; strict integer source-motif duals "<<lit<<" out of "<<checks<<" checked; all else open."<<endl;}
