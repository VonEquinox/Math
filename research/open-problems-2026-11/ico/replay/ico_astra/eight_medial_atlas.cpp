// Exact fiber-aware atlas, all omission masks in blocks of 64. This never interprets any failure for just one possible lift as failure of a whole signed dictionary. A pair of true same-/different-type facets meeting in even an unchosen source circuit must meet over a genuine physical vertex/edge.
#define main simple_surplus_main
#include "eight_medial_surplus.cpp"
#undef main
using VV=vector<U>;
int n0,d0,bs;
vector<U> omissions,om[47];
struct Mask {U m;int q;bool operator<(const Mask&b)const{return tie(m,q)<tie(b.m,b.q);}};
struct Raw{U a;int t;const VV *init;};
struct Weak0{int q;const VV *ac;};struct Cross0{int q;const VV *ac;U other;};struct Choices0{vector<Weak0>s;vector<Cross0>c;};
VV UN;map<Mask,VV>cache;
const VV* exact0(U m,int q){auto [it,ok]=cache.try_emplace({m,q});auto &b=it->second;if(!ok)return &b;b.assign(bs,0);if(!m&&q==0)b=UN;else if(q==1&&sz(m)==1)b=om[ct(m)];else if(q>sz(m)||q<0){}else for(int j=0;j<(int)omissions.size();j++)if(sz(omissions[j]&m)==q)b[j>>6]|=U(1)<<(j%64);return &b;}
int main(int ac,char**av){assert(ac==7);n0=atoi(av[3]);d0=n0-30;int sh=atoi(av[4]),mod=atoi(av[5]);cap=atoi(av[6]);assert(d0>=1&&d0<=4);auto rec=[&](auto&&rec,int st,int left,U s)->void{if(!left){omissions.push_back(s);return;}for(int j=st;j<=n0-left;j++)rec(rec,j+1,left-1,s|(U(1)<<j));};rec(rec,0,d0,0);bs=(omissions.size()+63)/64;UN.assign(bs,0);for(int i=0;i<n0;i++)om[i].assign(bs,0);for(int j=0;j<(int)omissions.size();j++){U b=U(1)<<(j%64);UN[j>>6]|=b;for(U u=omissions[j];u;u&=u-1)om[ct(u)][j>>6]|=b;}
 ifstream fin(av[1]);ofstream out(av[2]);string l;int all=0,zno=0,yes=0,unknown=0;long long sumres=0;
 while(getline(fin,l)){istringstream src(l);int id,chart,zz,N,shorts;string mult;src>>id>>chart>>zz>>mult>>N>>shorts;if(N!=n0||id%mod!=sh)continue;++all;U v[2048]={};for(int j=0;j<N;j++){int m;src>>m;v[m]|=U(1)<<j;}for(int j=0;j<11;j++)for(int m=0;m<2048;m++)if(m>>j&1)v[m]|=v[m^(1<<j)];vector<U>ff(v,v+2048);sort(ff.begin(),ff.end());ff.erase(unique(ff.begin(),ff.end()),ff.end());ff.erase(remove_if(ff.begin(),ff.end(),[&](U x){return sz(x)<3||sz(x)>5+d0;}),ff.end());
 cache.clear();vector<Raw>F;vector<vector<int>>ix[2];for(auto&i:ix)i.resize(N);for(U f:ff)for(int t=0;t<2;t++){int k=3+2*t,h=sz(f)-k;if(h<0||h>d0)continue;int j=F.size();F.push_back({f,t,exact0(f,h)});for(U a=f;a;a&=a-1)ix[t][ct(a)].push_back(j);}
 vector<vector<Choices0>>V(F.size());for(int j=0;j<(int)F.size();j++){auto[u,t,init]=F[j];for(U a=u;a;a&=a-1){int i=ct(a);auto&cc=V[j].emplace_back();for(int q:ix[t][i])if(q!=j){U s=(F[q].a&u)^(U(1)<<i);if(sz(s)<=d0)cc.s.push_back({q,exact0(s,sz(s))});}for(int q:ix[1-t][i]){U s=F[q].a&u;int z=sz(s)-2;if(z>=0&&z<=d0)cc.c.push_back({q,exact0(s,z),s^(U(1)<<i)});}}}
 vector<U>acc(F.size());long long checked=0,total=0;int code=0,rr=0;U last=0;for(int w=0;w<bs&&code!=1;w++){U live=UN[w];for(int j=0;j<(int)F.size();j++)acc[j]=(*F[j].init)[w];
 for(int it=0;live&&it<12;it++){rr++;bool ch=0;for(int j=0;j<(int)F.size()&&live;j++){auto[u,t,x]=F[j];U a=acc[j]&live;int k=0;for(U mm=u;a&&mm;mm&=mm-1,k++){int i=ct(mm);const auto&cc=V[j][k];U s=om[i][w];for(auto&q:cc.s)s|=(*q.ac)[w]&acc[q.q];a&=s;if(!a)break;U by[47]={};for(auto&q:cc.c){U e=(*q.ac)[w]&acc[q.q]&a;if(!e)continue;for(U b=q.other;b;b&=b-1){int t=ct(b);by[t]|=e&~om[t][w];}}s=om[i][w];U seen=0;for(U b=u^(U(1)<<i);b;b&=b-1){int t=ct(b);s|=seen&by[t];seen|=by[t];}a&=s;}if(a!=acc[j])ch=true,acc[j]=a;}
 for(int i=0;i<N&&live;i++)for(int t=0;t<2;t++){U x=om[i][w],y=0;for(int j:ix[t][i]){x|=y&acc[j];y|=acc[j];}if(live&~x)live&=x,ch=true;}if(!ch)break;}
 total+=sz(live);for(U u=live;u&&code!=1;u&=u-1){U omit=omissions[64*w+ct(u)];checked++;int r=test(ff,shorts,N,omit);if(r==1)code=1,last=omit;else if(r==2)code=2,last=omit;}}
 zno+=code==0;yes+=code==1;unknown+=code==2;sumres+=total;out<<id<<" "<<code<<" "<<last<<" "<<total<<" "<<checked<<" "<<rr<<"\n";}
 cout<<"PASS atlas exact union physical circuits "<<n0<<" omitted masks "<<omissions.size()<<" shard "<<sh<<"/"<<mod<<" charts "<<all<<" full excluded/weakly candidate/open "<<zno<<" "<<yes<<" "<<unknown<<" residual subset comp "<<sumres<<endl;}
