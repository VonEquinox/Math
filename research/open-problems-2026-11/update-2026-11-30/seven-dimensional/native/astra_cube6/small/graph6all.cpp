#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int K,M,F5;
int pc(U v){return __builtin_popcountll(v);}struct Pt{int E,cap,b,wt;array<U,4>law{}; U reach=0;};
int harmon(int d){return array<int,7>{0,60,90,110,125,137,147}[d];}
int weight(int n,int z){static const int row[][7]={{},{60},{30,30},{20,10,20},{15,5,5,15},{12,3,2,3,12},{10,2,1,1,2,10}};return row[n][z-1];}
int main(int ac,char**av){K=atoi(av[1]);M=atoi(av[2]);F5=atoi(av[3]);string src=av[4],base=av[5];vector<int>E;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)E.push_back(1<<i|1<<j);
 vector<int>vs;for(int x=1;x<128;x++)if(pc(x)<=3)vs.push_back(x);
 vector<Pt>P;array<int,7> lab{};auto part=[&](auto&&r,int i,int n)->void{
 if(i<7){for(int z=0;z<=n;z++){lab[i]=z;r(r,i+1,max(z+1,n));}return;}
 if(n<=1||n>=7)return;Pt b{};b.b=n;int f=n==2?K:n==3?(3*K+1)/2:n==4?(11*K+5)/6:n==5?(25*K+11)/12:F5;b.cap=M-f;b.wt=60*M-K*harmon(n-1);
 for(int j=0;j<21;j++){int e=E[j];if(lab[__builtin_ctz(e)]==lab[__builtin_ctz(e&(e-1))])b.E|=1<<j;}
 for(int j=0;j<63;j++){int h=0,z=0;bool ok=true;for(int x=0;x<7;x++){h|=(vs[j]>>x&1)<<lab[x];z|=((vs[j]>>x&1)^1)<<lab[x];}if(h&z)continue;int s=min(pc(h),pc(z));b.law[s]|=1ull<<j;b.reach|=1ull<<j;}P.push_back(b);
 };part(part,1,1);
 map<int,int>ei;for(int i=0;i<21;i++)ei[E[i]]=i;int perm[6][21];for(int a=0;a<6;a++)for(int j=0;j<21;j++){int e=E[j];if(((e>>a)^(e>>(a+1)))&1)e^=3<<a;perm[a][j]=ei[e];}
 vector<U>all;ifstream fs(src+"/nonedge.bin",ios::binary);U z;while(fs.read((char*)&z,8))all.push_back(z);assert(all.size()==223538);
 U layer[4]={};for(int j=0;j<63;j++)layer[pc(vs[j])]|=1ull<<j;
 vector<U>cut;for(int j=0;j<21;j++){U m=0;for(int i=0;i<63;i++)if(pc(E[j]&vs[i])==1)m|=1ull<<i;cut.push_back(m);}
 vector<char>seen(1<<21);ofstream gf(base+".graphs"),pr(base+".parts"),cf(base+".cols",ios::binary);for(auto s:P)pr<<s.E<<' '<<s.reach<<' '<<s.cap<<' '<<s.b<<endl;
 int nall=0,ng=0,nzero=0;for(int g=0;g<(1<<21);g++){if(seen[g])continue;nall++;vector<int>o={g};seen[g]=1;
  for(int a=0;a<(int)o.size();a++)for(auto &p:perm){int t=0;for(int b=o[a];b;b&=b-1)t|=1<<p[__builtin_ctz(b)];if(!seen[t]){seen[t]=1;o.push_back(t);}}
  int ne=pc(g),h=M-ne;if(ne<1||h<0||32*ne+24*h<63*K)continue;bool ok=true;
  for(auto b:P)if(pc(b.E&g)>b.cap)ok=false;if(!ok)continue;
  int d[63];U active=0;for(int i=0;i<63;i++){d[i]=K;for(int m=g;m;m&=m-1)d[i]-=cut[__builtin_ctz(m)]>>i&1;d[i]=max(0,d[i]);if(d[i])active|=1ull<<i;if(d[i]>h)ok=false;}if(!ok)continue;
  // Determine single column primitives and projection checks; tighter budgets first.
  struct Cond{int low;array<pair<U,int>,3> wr;U reach;int cutlack;};
  vector<Cond>cond;for(auto s:P){int vanish=pc(s.E&g);int slack=s.cap-vanish,W=s.wt-60*vanish;if(W>=60&&slack>0)continue;
   Cond c{};c.reach=s.reach;c.low=60-W;c.cutlack=slack;
   for(int r=1;r<=min(3,s.b/2);r++)c.wr[r-1]={s.law[r],weight(s.b-1,r)};cond.push_back(c);}
  sort(cond.begin(),cond.end(),[](auto&a,auto&b){return a.low>b.low;});
  int mass=0,wd=0,lowD=60-(60*M-147*K);for(int i=0;i<63;i++){mass+=d[i];wd+=d[i]*weight(6,pc(vs[i]));}
  vector<int>ids;for(int j=0;j<(int)all.size();j++){U c=all[j];int w=10*pc(c&layer[1])+2*pc(c&layer[2])+pc(c&layer[3]);
   if(w<lowD||pc(c&active)<mass-24*(h-1))continue;U ca=c&active;if(10*pc(ca&layer[1])+2*pc(ca&layer[2])+pc(ca&layer[3])<wd-60*(h-1))continue;
   bool yes=true;for(auto &q:cond){U a=q.reach&c;if(!a&&!q.cutlack){yes=0;break;}int aw=0;for(auto [r,v]:q.wr)aw+=v*pc(r&c);if(aw<q.low){yes=0;break;}}
   if(yes)ids.push_back(j);}
  int id=ng++,sz=ids.size();gf<<id<<' '<<g<<' '<<ne<<' '<<o.size()<<' '<<sz;for(int v:d)gf<<' '<<v;gf<<endl;for(int j:ids)cf.write((const char*)&j,4);if(ids.empty())nzero++;
 }
 cout<<"all 7-label simple graph S7 orbits "<<nall<<", retained "<<ng<<", root empty "<<nzero<<endl;
}
