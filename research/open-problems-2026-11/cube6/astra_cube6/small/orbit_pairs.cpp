// Exact 2D joint counts on vertex orbits of the cut-graph automorphism group.
// This uses no assumption that the unknown selected multiset is invariant.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using Bits=bitset<512>;int pc(U a){return __builtin_popcountll(a);}
struct Dsu{int p[63];Dsu(){iota(p,p+63,0);}int r(int i){while(i!=p[i])i=p[i];return i;}void u(int a,int b){p[r(a)]=r(b);}};
struct Cas{int g,o;vector<int>t,c;vector<vector<int>>J;};
vector<U>A,L(4);vector<int>V,E;struct Gf{int gm;array<int,63>d;vector<U>orb;};vector<Gf>G;
struct W{U m;int l,D,size;};
struct Engine{Cas &c;Gf &gr;int sx[4]={};vector<W>w;vector<vector<int>>perm;int tests=0;
 Engine(Cas&c):c(c),gr(G[c.g]){
  for(int l=1;l<=3;l++){for(int i=0;i<63;i++)if(L[l]>>i&1)sx[l]-=gr.d[i];for(int t=0;t<c.t.size();t++)sx[l]+=c.c[t]*pc(L[l]&A[c.J[t][0]]);}
  for(U m:gr.orb){int ci=__builtin_ctzll(m),l=pc(V[ci]),d=0;for(U x=m;x;x&=x-1)d+=gr.d[__builtin_ctzll(x)];w.push_back({m,l,d,pc(m)});}
 }
 bool test(int ii,int jj){
  auto u=w[ii],v=w[jj];int ex=sx[u.l],ey=sx[v.l];if(ex<0||ey<0)return false;
  int dx=u.D,dy=v.D,ux=u.D+ex,uy=v.D+ey;
  bool same=u.l==v.l,both=same&&(u.m|v.m)==L[u.l];if(u.m==L[u.l])dx=ux;if(v.m==L[v.l])dy=uy;
  abs_h:
  int h=accumulate(c.c.begin(),c.c.end(),0);ux=min(ux,u.size*h);uy=min(uy,v.size*h);assert(ux<512&&uy<512);if(dx>ux||dy>uy)return false;
  vector<vector<pair<int,int>>> options;vector<int>n;int b1=0,b2=0;
  for(int k=0;k<c.c.size();k++){vector<pair<int,int>>q;for(int j:c.J[k])q.push_back({pc(A[j]&u.m),pc(A[j]&v.m)});sort(q.begin(),q.end());q.erase(unique(q.begin(),q.end()),q.end());
   int lo1=q[0].first,lo2=100;for(auto[a,b]:q)lo2=min(lo2,b);b1+=lo1*c.c[k];b2+=lo2*c.c[k];
   for(auto&[a,b]:q){a-=lo1;b-=lo2;}if(q.size()>1)options.push_back(move(q)),n.push_back(c.c[k]);
  }
  dx=max(0,dx-b1);dy=max(0,dy-b2);ux-=b1;uy-=b2;if(ux<dx||uy<dy)return false;
  int total=u.D+v.D+ex-b1-b2;vector<Bits>dp(ux+1),nx(ux+1);dp[0].set(0);
  int mx=0;for(int k=0;k<n.size();k++)for(int t=0;t<n[k];t++){
   fill(nx.begin(),nx.end(),Bits());int mx1=0;for(auto[a,b]:options[k])for(int i=0;i<=min(mx,ux-a);i++)if(dp[i].any()){nx[i+a]|=dp[i]<<b;mx1=max(mx1,i+a);}dp.swap(nx);mx=mx1;}
  for(int i=dx;i<=ux;i++){int low=both?max(dy,total-i):dy;int hi=same?min(uy,total-i):uy;
   for(int j=low;j<=hi;j++)if(dp[i][j])return true;}
  return false;
 }
 bool run(int limit){vector<tuple<int,int,int>> pairs;for(int i=0;i<w.size();i++)for(int j=0;j<i;j++){auto a=w[i],b=w[j];if(!a.D&&!b.D)continue;int sc=10*(a.l==b.l)+(a.size+b.size)*2+((a.m|b.m)==L[a.l])*200;if(a.size==1&&b.size==1)sc-=20;pairs.emplace_back(-sc,i,j);}
  sort(pairs.begin(),pairs.end());for(auto[s,i,j]:pairs){if(tests++>=limit)break;if(!test(i,j))return false;}return true;}
};
int main(int ac,char**av){string pre=av[1];int maxTests=atoi(av[4]);int idx[128]{},ei[128]{};for(int x=1;x<128;x++)if(pc(x)<=3){idx[x]=V.size();L[pc(x)]|=1ull<<V.size();V.push_back(x);}for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)ei[(1<<a)|(1<<b)]=E.size(),E.push_back((1<<a)|(1<<b));
 ifstream ff(pre+".graphs");int g,m,e,o,n;while(ff>>g>>m>>e>>o>>n){Gf a{};a.gm=m;for(int &x:a.d)ff>>x;G.push_back(a);}
 ifstream fs("nonedge.bin",ios::binary);U a;while(fs.read((char*)&a,8))A.push_back(a);
 ifstream in(av[2]);ofstream out(av[3]);int yes=0,num=0;long long t=0;while(in>>g>>o>>n){Cas c{g,o};for(int i=0;i<n;i++){int v,h,s;in>>v>>h>>s;c.t.push_back(v);c.c.push_back(h);c.J.emplace_back(s);}for(auto&v:c.J)for(int&j:v)in>>j;
  if(G[g].orb.empty()){
   Dsu d;array<int,7>p={0,1,2,3,4,5,6};do{int gm=G[g].gm,mg=0;auto mapmask=[&](int x){int q=0;for(int i=0;i<7;i++)if(x>>i&1)q|=1<<p[i];return q;};
    for(int y=gm;y;y&=y-1)mg|=1<<ei[mapmask(E[__builtin_ctz(y)])];if(mg!=gm)continue;
    for(int i=0;i<63;i++){int u=mapmask(V[i]);if(pc(u)>3)u^=127;d.u(i,idx[u]);}
   }while(next_permutation(p.begin(),p.end()));map<int,U>bb;for(int i=0;i<63;i++)bb[d.r(i)]|=1ull<<i;for(auto [i,u]:bb)G[g].orb.push_back(u);}
  Engine engine(c);bool z=engine.run(maxTests);t+=engine.tests;num++;
  if(z){yes++;out<<g<<" "<<o<<" "<<c.t.size();for(int i=0;i<n;i++)out<<" "<<c.t[i]<<" "<<c.c[i]<<" "<<c.J[i].size();for(auto&v:c.J)for(int j:v)out<<" "<<j;out<<endl;}
 }
 cout<<"TOTAL "<<num<<" profiles -> "<<yes<<" after "<<t<<" paired-orbit exact spectra"<<endl;return 0;}
