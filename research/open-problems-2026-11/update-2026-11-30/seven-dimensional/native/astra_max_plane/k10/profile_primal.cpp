// Primal exploration only; unsuccessful attempts are not lower-bound evidence.
// Every reported witness is tested on the original 63 lower bounds.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U x){return __builtin_popcountll(x);}uint64_t rng=98372135425633ULL;uint64_t rr(){rng^=rng<<7;rng^=rng>>9;return rng;}
vector<U>A;struct Gr{int mask;array<int,63>d;};vector<Gr>GG;struct Slot{vector<int>dom;int v;};
std::ofstream* nearout=nullptr; long long tries=0,steps=0;int closest=64;
bool improve(vector<Slot>s,int g,int o,int scale){auto&d=GG[g].d;int h=s.size();array<int,63>c{},weight;weight.fill(1);vector<int>bestSol;int best=99,noimp=0;int iters=scale;
 auto upd=[&](U m,int delta){while(m){int i=__builtin_ctzll(m);m&=m-1;c[i]+=delta;}};
 for(auto&x:s){x.v=x.dom[rr()%x.dom.size()];upd(A[x.v],1);}
 vector<unordered_map<int,int>>tab(h);
 for(int at=0;at<iters;at++){steps++;U bad=0,eq=0,bs[4]={};int E=0;for(int i=0;i<63;i++){if(c[i]<d[i])bad|=U(1)<<i,E+=d[i]-c[i];else if(c[i]==d[i])eq|=U(1)<<i;for(int b=0;b<4;b++)if(weight[i]>>b&1)bs[b]|=U(1)<<i;}
  if(!E){for(int i=0;i<63;i++){int z=0;for(auto&x:s)z+=A[x.v]>>i&1;assert(z>=d[i]);}cout<<"WITNESS "<<g<<" "<<o<<" cutgraph "<<GG[g].mask<<" noncuts";for(auto&x:s)cout<<' '<<x.v;cout<<endl;return true;}
  if(E<best){best=E;noimp=0;bestSol.clear();for(auto&x:s)bestSol.push_back(x.v);if(E<=1&&nearout){*nearout<<g<<" "<<o<<" "<<GG[g].mask;for(auto&y:s)*nearout<<" "<<y.v;*nearout<<std::endl;}if(E<closest){closest=E;cout<<"best remaining unweighted cover deficit "<<E<<" graph "<<g<<" profile "<<o<<" tries "<<tries<<" search_steps "<<steps<<endl;}if(E<=2)iters=max(iters,2*scale);}else noimp++;
  if(noimp>70){noimp=0;weight.fill(1);if(rr()%2)for(int j=0;j<h;j++){int n=rr()%5?bestSol[j]:s[j].dom[rr()%s[j].dom.size()];upd(A[s[j].v],-1);s[j].v=n;upd(A[n],1);}continue;}
  if(at%13==7)for(int i=0;i<63;i++)if((bad>>i&1)&&weight[i]<14)weight[i]++;
  int bestd=-INT_MAX,which=-1,tone=-1,nt=0;int f=rr()%pc(bad);U ub=bad;while(f--)ub&=ub-1;U flag=ub&-ub;
  auto wgt=[&](U a){return pc(a&bs[0])+2*pc(a&bs[1])+4*pc(a&bs[2])+8*pc(a&bs[3]);};
  for(int j=0;j<h;j++){U old=A[s[j].v];U mask=bad|(eq&old);int base=wgt((bad|eq)&old);for(int u:s[j].dom){if(u==s[j].v||!(flag&A[u]))continue;int gain=wgt(mask&A[u])-base;if(tab[j].count(u)&&tab[j][u]>at&&gain<=0)continue;
   if(gain>bestd){bestd=gain;which=j;tone=u;nt=1;}else if(gain==bestd&&++nt&&rr()%nt==0){which=j;tone=u;}}}
  if(which<0||rr()%70==0){which=rr()%h;tone=s[which].dom[rr()%s[which].dom.size()];}auto&x=s[which];tab[which][x.v]=at+2+rr()%7;upd(A[x.v],-1);x.v=tone;upd(A[tone],1);
 }
 return false;
}
int main(int ac,char**av){if(ac<5)return 2;std::ofstream ns;if(const char*nm=getenv("NEARFILE")){ns.open(nm);nearout=&ns;}string dir=av[1];int repeat=atoi(av[3]),scale=atoi(av[4]);uint64_t seed=ac>5?stoull(av[5]):91230945;rng^=seed;ifstream f(dir+"/nonedge.bin",ios::binary);U m;while(f.read((char*)&m,8))A.push_back(m);
 ifstream fg(dir+"/six10.graphs");int gid,o,ng,E,sz;Gr g;while(fg>>gid>>g.mask>>E>>o>>sz){for(int&x:g.d)fg>>x;GG.push_back(g);}
 ifstream ff(av[2]);string s;vector<string>ls;while(getline(ff,s))ls.push_back(s);mt19937_64 random(seed);shuffle(ls.begin(),ls.end(),random);
 for(int k=0;k<repeat;k++)for(auto&l:ls){stringstream is(l);is>>gid>>o>>ng;vector<int>ct(ng),lens(ng);for(int a=0;a<ng;a++){int t;is>>t>>ct[a]>>lens[a];}vector<Slot>ss;for(int a=0;a<ng;a++){Slot v;v.dom.resize(lens[a]);for(int&u:v.dom)is>>u;for(int j=0;j<ct[a];j++)ss.push_back(v);}if(!is)continue;tries++;if(improve(ss,gid,o,scale))return 0;
  if(tries%5000==0)cout<<"visited "<<tries<<" lowest single run "<<closest<<endl;}
 cout<<"No witness in finite heuristic run; not an impossibility certificate. visits "<<tries<<" steps "<<steps<<" closest "<<closest<<endl;
}
