#include <iostream>
#include <vector>
#include <array>
#include <algorithm>
#include <map>
#include <unordered_map>
#include <set>
#include <cassert>
#include <numeric>
#include <cstdint>
using namespace std;using B=uint32_t;
int pc(B x){return __builtin_popcount(x);}int fst(B x){return __builtin_ctz(x);}
struct Ch{int N,id,s[4],a[10],cap[21];B sup[21],ok[16];};
struct Opt{B m,nodes,av;int k,e;uint64_t comp{},bridge{};};
B K[30],G[30],Gi[30],Ap[30],An[30],Cols[30],Inv[22];int U[30];
int N,d,w,idx,n0,ne;B Jdense=0;const B FULL=(1u<<30)-1;
B flood(B m,int a){B x=1u<<a,t=0;while(t!=x){t=x;for(B y=m;y;y&=y-1)if(K[fst(y)]&t)x|=K[fst(y)];}return x;}
bool pure(B x){for(B y=x;y;y&=y-1){int a=fst(y);if(K[a]&~flood(x^(1u<<a),U[a]))return false;}return true;}
bool square(B u,int b){
 B z=1u<<b;
 for(B L=u;L;L&=L-1){
  int p=fst(L);if(pc(G[p])!=2||!(G[p]&z))continue;B x=G[p]^z;
  for(B R=L&(L-1);R;R&=R-1){
   int q=fst(R);if(pc(G[q])!=2||!(G[q]&z)||G[p]==G[q])continue;B y=G[q]^z;
   B T=u^((1u<<p)|(1u<<q));
   for(B A=T;A;A&=A-1){
    int r=fst(A);if(pc(G[r])!=2||!(G[r]&x)||(G[r]&z))continue;B v=G[r]^x;
    if(!v||v==y)continue;
    for(B C=T^(1u<<r);C;C&=C-1){
     int s=fst(C);if(G[s]!=(v|y))continue;
     B off=T^((1u<<r)|(1u<<s));
     if(!off||(Gi[fst(off)]&z))return true;
    }
   }
  }
 }
 return false;
}
int need(B f,int b,int s){
 B T=0,H=0;for(B x=f;x;x&=x-1){int i=fst(x);T|=G[i];if(pc(G[i])==2)H|=1u<<i;}
 B om=~(1u<<b);
 if(pc(T&om)<=s)return 0;
 if(pc(T&om)>s+d)return d+1;
 for(B x=H;d>0&&x;x&=x-1){
  int i=fst(x);B g=0;for(B y=f^(1u<<i);y;y&=y-1)g|=G[fst(y)];
  if(pc(g&om)+1<=s)return 1;
 }
 for(B x=H;d>=2&&x;x&=x-1)for(B y=x&(x-1);y;y&=y-1){
  int i=fst(x),j=fst(y);B g=0;for(B z=f^(1u<<i)^(1u<<j);z;z&=z-1)g|=G[fst(z)];
  if(pc(g&om)+2<=s)return 2;
 }
 return d+1;
}
 
B trim(B x,B d){
 B y=x^1;while(x!=y){y=x;for(B q=FULL^d;q;q&=q-1){int j=fst(q);if(!(x&Ap[j]))x&=~An[j];if(!(x&An[j]))x&=~Ap[j];}}
 for(B q=d;q;q&=q-1){int j=fst(q);if(!(x&(Ap[j]|An[j])))return 0;}
 return x;
}
// Independent dual-side BFS alternating augmentations.
bool match(const vector<B>&C){
 if(C.size()>unsigned(N))return false;
 int nr=C.size(),got=0;B CM[21]={};
 for(int i=0;i<nr;i++)for(B t=C[i];t;t&=t-1)CM[fst(t)]|=1u<<i;
 int left[21],right[21];fill(left,left+nr,-1);fill(right,right+N,-1);
 for(int root=N-1;root>=0;root--){
  if(right[root]>=0)continue;int fr[21],q0=0,q1=1,from[21];fr[0]=root;
  fill(from,from+nr,-1);B seenl=0,seenr=1u<<root;int endpoint=-1;
  while(q0<q1&&endpoint<0){
   int i=fr[q0++];for(B t=CM[i]&~seenl;t;t&=t-1){
    int a=fst(t);seenl|=1u<<a;from[a]=i;
    if(left[a]<0){endpoint=a;break;}
    int newr=left[a];if(!(seenr>>newr&1)){seenr|=1u<<newr;fr[q1++]=newr;}
   }
  }
  if(endpoint<0)continue;
  for(int a=endpoint;a>=0;){
   int r=from[a],old=right[r];right[r]=a;left[a]=r;a=old;
  }
  if(++got==nr)return true;
 }
 return nr==0;
}
vector<vector<int>> parts[16];
void buildparts(int M,int j,vector<int>&A,vector<vector<int>>&C){
 if(!M){if(!A.empty())C.push_back(A);return;}
 int e=fst(M);B r=1u<<e;B V=M^r;
 for(B b=V;;b=(b-1)&V){
  A.push_back(r|b);buildparts(V^b,j+1,A,C);A.pop_back();if(!b)break;
 }
}
bool search(const vector<vector<vector<B>>>&P, int z, int spare,vector<B>&M){
 if(z==(int)P.size())return match(M);
 // If partial bipartite constraints already impossible, future can't help.
 if(!match(M))return false;
 for(const auto&a:P[z]){
  int r=a.size()-1;if(r>spare)continue;
  for(B d:a)M.push_back(d);
  if(search(P,z+1,spare-r,M))return true;
  M.resize(M.size()-a.size());
 }
 return false;
}
long long cct=0,live=0;map<pair<int,int>,long long>CC,SS;
bool testmain(const Ch&h,int b,B c,array<Opt,3> fo,B Fadv,const array<B,10>&U0){
 B FA[4]={fo[0].m,fo[1].m,fo[2].m,c},AA[10];
 for(int i=0;i<10;i++){
  AA[i]=0;for(int k=0;k<4;k++)if(!(h.a[i]>>k&1))AA[i]|=FA[k];
 }
 B inv[22]={},reqs[16]={};
 for(int j=0;j<30;j++)for(B t=Gi[j]|(pc(G[j])==1?G[j]:0);t;t&=t-1)inv[fst(t)]|=1u<<j;
 int must=8;for(int i=0;i<3;i++)if(h.s[i]==3)must|=1<<i;
 for(int j=0;j<N;j++)for(int k=0;k<16;k++)if(((h.cap[j]&must)&k)==(h.cap[j]&must))reqs[k]|=1u<<j;
 int positions[22]={};for(int j=0;j<n0;j++)for(int i=0;i<4;i++)if(inv[j]&FA[i])positions[j]|=1<<i;
 B CC[22]={};
 auto sup_test=[&](const B r,bool exact){
  B rr[10];
  for(int s=0;s<10;s++)rr[s]=trim(r&U0[s],AA[s]);
  B e=0;
  for(int j=0;j<N;j++){
   bool ok=true;B u=0;
   for(B t=h.sup[j];t;t&=t-1){
    int i=fst(t);u|=rr[i];if(!rr[i]){ok=false;break;}
   }
   if(ok&&(!exact||!(r&~u)))e|=1u<<j;
  }
  return e;
 };
 for(int i=0;i<n0;i++)if(i!=b){CC[i]=sup_test(Inv[i],i<ne)&reqs[positions[i]];
    if(Jdense&&!(Jdense>>i&1))for(int j=0;j<N;j++)if(h.cap[j]&7)CC[i]&=~(1u<<j);if(!CC[i])return false;}
 vector<B> EX{0};
 for(B x=Fadv;d>0&&x;x&=x-1){
  B a=x&-x;EX.push_back(a);
  for(B y=x&(x-1);d>=2&&y;y&=y-1)EX.push_back(a|(y&-y));
 }
 for(B ex:EX){
  {
   vector<B>M;bool ok=true;int req[22]={};
   for(int i=0;i<4;i++){
    for(B t=FA[i];t;t&=t-1){
     int j=fst(t);
     if(ex>>j&1){
      B q=sup_test(Cols[j],false)&h.ok[1<<i]&reqs[1<<i];if(!q){ok=false;break;}M.push_back(q);
     }else for(B m=G[j];m;m&=m-1)req[fst(m)]|=1<<i;
    }
    if(!ok)break;
   }
   if(ok){
    int spare=d-pc(ex);
    vector<vector<vector<B>>> W;
    for(int j=0;j<n0;j++)if(j!=b){
     if(j>=ne||pc(req[j])<=1||!spare){
      B u=CC[j]&h.ok[req[j]];if(!u){ok=false;break;}M.push_back(u);
     }else{
      vector<vector<B>> A;
      for(const auto&p:parts[req[j]]){
       if(p.size()>unsigned(spare+1))continue;
       vector<B>V;
       for(int a:p)if(B u=CC[j]&h.ok[a])V.push_back(u);else break;
       if(V.size()==p.size())A.push_back(V);
      }
      if(A.empty()){ok=false;break;}
      sort(A.begin(),A.end(),[](auto&a,auto&b){return a.size()<b.size();});
      W.push_back(A);
     }
    }
    if(ok){
     sort(W.begin(),W.end(),[](auto&a,auto&b){return a.size()<b.size();});
     if(search(W,0,spare,M))return true;
    }
   }
  }
 }
 return false;
}


long long before_small=0,after_small=0;
bool test(const Ch&h,int b,B c,array<Opt,3> fo,B Fadv){
 ++before_small;
 int j=fst(c),k=fst(c^(1u<<j));B fa[4]={fo[0].m,fo[1].m,fo[2].m,c};
 B a[10];for(int i=0;i<10;i++){a[i]=0;for(int r=0;r<4;r++)if(!(h.a[i]>>r&1))a[i]|=fa[r];}
 vector<B> m;for(int i=0;i<N;i++)if(h.cap[i]>>3&1)m.push_back(h.sup[i]);assert(m.size()==2);
 B RR[2]={Cols[j],Cols[k]},LL[2]={0,0};
 bool bothinside=pc(G[j])==2&&pc(G[k])==2;
 bool bothoutside=pc(G[j])==1&&pc(G[k])==1;
 if(bothinside){
  if(!d)return false;
  B p=1u<<b;
  assert(!(G[j]&G[k]));
  bool a0=(G[j]&p)!=0,z0=(G[k]&p)!=0;
  if(!a0&&!z0)return false;
  int t=a0?0:1;
  RR[t]=Inv[fst((a0?G[j]:G[k])^p)];LL[t]=RR[t];
  LL[t^1]=RR[t^1]; // exempt standalone source b cannot own this other literal target.
 }
 if(bothoutside){
  LL[0]=RR[0]&~(Gi[j]>>b&1?Inv[b]:0u);
  LL[1]=RR[1]&~(Gi[k]>>b&1?Inv[b]:0u);
 }
 if(!(bothinside||bothoutside)){
  array<B,10> X;
  for(int i=0;i<10;i++)X[i]=trim(~0u,a[i]);
  ++after_small;return testmain(h,b,c,fo,Fadv,X);
 }
 for(int z=0;z<2;z++){
  array<B,10>X;
  bool ok=true;
  for(int i=0;i<10;i++){
   B r=~0u;if(m[z]>>i&1)r&=RR[0];if(m[z^1]>>i&1)r&=RR[1];
   X[i]=trim(r,a[i]);if(!X[i]){ok=false;break;}
  }
  if(!ok)continue;
  B u=0,v=0;
  for(int i=0;i<10;i++){if(m[z]>>i&1)u|=X[i];if(m[z^1]>>i&1)v|=X[i];}
  if((LL[0]&~u)||(LL[1]&~v))continue;
  ++after_small;
  if(testmain(h,b,c,fo,Fadv,X))return true;
 }
 return false;
}
using W=uint64_t;
struct Prof{W comp,bridge;};
map<B,Prof> pro;
// Component-indicator minors in at most 6 columns have absolute value
// at most 6^3 < prime 1009 by Hadamard; this modular rank is exact over Q.
struct MaskBasis{
 int u[6][6]={{0}};
 static int mod(int x){x%=1009;return x<0?x+1009:x;}
 bool insert(B a,bool save){
  int x[6];for(int j=0;j<6;j++)x[j]=a>>j&1;
  for(int j=0;j<6;j++)if(x[j]){
   if(!u[j][j]){if(save)copy(x+j,x+6,u[j]+j);return true;}
   for(int k=j+1;k<6;k++)x[k]=mod(x[k]*u[j][j]-x[j]*u[j][k]);
   x[j]=0;
  }
  return false;
 }
 void push(B a){insert(a,true);}
 bool has(B a){return !insert(a,false);}
};
Prof profile(B q){
 W s=0,t=0;B left=63;
 while(left){int v=fst(left);B g=flood(q,v);s|=1ull<<g;left&=~g;}
 for(B x=q;x;x&=x-1){int j=fst(x);B g=flood(q^(1u<<j),U[j]);if(K[j]&~g)t|=1ull<<g;}
 return {s,t};
}
struct HH{
 size_t operator()(pair<W,W> p)const{
  return (p.first^(p.first>>29))*(0x9e3779b97f4a7c15ull)^((p.second^(p.second>>31))*0xc2b2ae3d27d4eb4full);
 }
};
unordered_map<pair<W,W>,bool,HH> memo;
bool commonpq(W p,W q){
 if(!q)return true;
 auto j=memo.find({p,q});if(j!=memo.end())return j->second;
 MaskBasis M;
 for(W w=p;w;w&=w-1)M.push(__builtin_ctzll(w));
 for(W w=q;w;w&=w-1)if(M.has(__builtin_ctzll(w)))return memo[{p,q}]=false;
 return memo[{p,q}]=true;
}
bool common(B a,B b,B c){
 auto [x,y]=pro[a];auto [u,v]=pro[b];auto [r,s]=pro[c];
 return commonpq(x|u|r,y|v|s);
}
long long early=0;

bool covercharts[32];
vector<pair<B,B>> seven;
void make7(){
 seven.clear();
 for(B J=0;J<(1u<<ne);J++)if(pc(J)==7){
  B f=0;
  for(int j=0;j<30;j++)if(pc(G[j])==2&&(G[j]&J)==G[j])f|=1u<<j;
  if(pc(f)==9)seven.emplace_back(J,f);
 }
 cerr<<"literal seven-point dense saturation sets "<<seven.size()<<"\n";assert(!seven.empty());
}
map<B,vector<pair<B,B>>> rects;
B incid(B f){
 B x=0;for(B a=f;a;a&=a-1)x|=Gi[fst(a)];return x;
}
bool rectangle(B J,int b,B a,B y,B z,const Ch&h){
 B X[3]={incid(a),incid(y),incid(z)};
 int i=0;while(h.s[i]!=4)i++;
 B us=X[(i+1)%3]&X[(i+2)%3],vs=X[i];
 for(auto[L,H]:rects[J]){
  if((L|H)>>b&1)continue;
  for(B l=L&us;l;l&=l-1) for(B r=H&us;r;r&=r-1){
   B c=(L|H)^(1u<<fst(l))^(1u<<fst(r));
   if((c&vs)==c)return true;
  }
 }
 return false;
}
void run7(const Ch&h,int b,B c,int sc){
 B small=K[fst(c)];
 for(auto [J,F]:seven){
  if(!(J>>b&1)||F&c)continue;
  // All 7 dense source shapes are true exposed endpoints, and all 9
  // receiving columns are actual induced edges. No dedicated dense target.
  for(B aa=F;aa;aa=(aa-1)&F){
   if(pc(aa)!=3)continue;
   for(B y=F^aa;y;y=(y-1)&(F^aa)){
    if(pc(y)!=3)continue;
    B z=F^aa^y;
    B nodes=small;for(B t=F;t;t&=t-1)nodes|=K[fst(t)];if(nodes!=63)continue;
    ++early;
    if(!common(aa,y,z))continue;
    if(!rectangle(J,b,aa,y,z,h))continue;
    // No spare consumed on a true dense target in this exact saturation.
    if(need(aa,b,h.s[0])||need(y,b,h.s[1])||need(z,b,h.s[2]))continue;
    CC[{N,d}]++;cct++;
    B fa=0;for(B m=c;m;m&=m-1)if(pc(G[fst(m)])==2)fa|=1u<<fst(m);
    Jdense=J;
    bool ok=test(h,b,c,{{{aa,0,0,3,0},{y,0,0,3,0},{z,0,0,3,0}}},fa);
    Jdense=0;
    if(ok){SS[{N,d}]++;live++;cout<<idx<<" "<<w<<" "<<N<<" "<<d<<" "<<h.id<<" "<<b<<" "<<c<<" "<<aa<<" "<<y<<" "<<z<<" "<<sc<<" 0 0 0\n";}
   }
  }
 }
}
long long dedication_branches=0,dedication_pruned=0;
void runone(const Ch&h,const vector<B>&F,int b,B c,int sc){
 if(min({h.s[0],h.s[1],h.s[2]})<3){dedication_pruned++;return;}
 int dense=0,total=0;
 for(int j=0;j<N;j++){dense+=(h.cap[j]&7)!=0;total+=h.cap[j]!=0;}
 if(total+1<=8){dedication_pruned++;return;}
 bool mix=false;for(int j=0;j<h.N;j++)if(!(h.sup[j]&~7u)){mix=true;break;}
 int wbits=0;for(int i=0;i<3;i++)if(h.s[i]==3)wbits|=1<<i;
 int pairbudget=0;
 for(int j=0;j<N;j++)pairbudget+=(h.cap[j]&3)!=0;
 if(dense==6){run7(h,b,c,sc);return;}
  B small=K[fst(c)];
  array<vector<Opt>,3>O;
  for(B x:F){
   int k=pc(x);if(x&c)continue;
   B node=0,avail=0;for(B y=x;y;y&=y-1){int j=fst(y);node|=K[j];avail|=Gi[j]|(pc(G[j])==1?G[j]:0);}
   bool sq=square(x,b);
   for(int i=0;i<3;i++){
    int n=h.s[i];
    if(k>min(5,n+1)||(k>n&&!sq))continue;
    int t=need(x,b,n);if(t+sc>d)continue;
    auto q=pro[x];O[i].push_back({x,node,avail,k,t,q.comp,q.bridge});
   }
  }
  for(auto a:O[0])for(auto y:O[1]){
   if(a.m&y.m||a.e+y.e+sc>d)continue;
   if(mix&&(wbits&3)==3&&pc(a.av&y.av&((1u<<ne)-1))<2)continue;
   if(need(a.m|y.m,b,pairbudget)+sc>d)continue;
   W pp=a.comp|y.comp,qq=a.bridge|y.bridge;
   if(!commonpq(pp,qq))continue;
   for(auto z:O[2]){
    if((a.m|y.m)&z.m||a.e+y.e+z.e+sc>d||((a.nodes|y.nodes|z.nodes|small)!=63))continue;
    if(mix){
     B vv[]={a.av,y.av,z.av};int q=pc(wbits);
     if(q>=2){
      B f=(1u<<ne)-1;
      for(int i=0;i<3;i++)if(wbits>>i&1)f&=vv[i];
      if(pc(f)<2)continue;
      bool hold=true;for(int i=0;i<3;i++)if(!(wbits>>i&1)&&!(f&vv[i]))hold=false;
      if(!hold)continue;
     }else if(q==1){
      int i=fst(wbits),j=(i+1)%3,k=(i+2)%3;
      if(d==0){
       if(pc(vv[i])<2||!(vv[i]&vv[j])||!(vv[i]&vv[k]))continue;
      }else if(!(vv[i]&(vv[j]|vv[k])&((1u<<ne)-1)))continue;
     }else if(!((vv[0]&vv[1])|(vv[0]&vv[2])|(vv[1]&vv[2])))continue;
    }
    if(need(a.m|y.m|z.m,b,dense)+sc>d)continue;
    ++early;
    if(!commonpq(pp|z.comp,qq|z.bridge))continue;
    CC[{N,d}]++;cct++;B Fadv=0;
    for(B t=a.m|y.m|z.m|c;t;t&=t-1)if(pc(G[fst(t)])==2)Fadv|=1u<<fst(t);
    if(!test(h,b,c,{a,y,z},Fadv))continue;
    SS[{N,d}]++;live++;
    cout<<idx<<" "<<w<<" "<<N<<" "<<d<<" "<<h.id<<" "<<b<<" "<<c<<" "<<a.m<<" "<<y.m<<" "<<z.m<<" "<<sc<<" "<<a.e<<" "<<y.e<<" "<<z.e<<"\n";
   }
  }
}
void run(const Ch&h,const vector<B>&F,const vector<int>&B0){
 vector<B> pairs;
 for(int i=0;i<30;i++)for(int j=i+1;j<30;j++)if(K[i]==K[j])pairs.push_back((1u<<i)|(1u<<j));
 assert(pairs.size()==15);
 int short1=-1,short2=-1;
 for(int j=0;j<N;j++)if(h.cap[j]&8){if(short1<0)short1=j;else{assert(short2<0);short2=j;}}
 assert(short2>=0);
 for(int b:B0)for(B c:pairs){
  int sc=need(c,b,h.s[3]);if(sc>d)continue;
  int u=fst(c),v=fst(c^(1u<<u));
  vector<B> drops;
  if(pc(G[u])==1&&pc(G[v])==1)drops={1u<<short1|1u<<short2};
  else if(pc(G[u])==2&&pc(G[v])==2)drops={1u<<short1,1u<<short2};
  else drops={0};
  for(B dd:drops){
   ++dedication_branches;
   Ch b0=h;
   for(B gg=dd;gg;gg&=gg-1){int j=fst(gg);b0.cap[j]&=8;}
   fill(b0.s,b0.s+4,0);fill(b0.ok,b0.ok+16,0);
   for(int i=0;i<N;i++){
    for(int j=0;j<4;j++)if(b0.cap[i]>>j&1)b0.s[j]++;
    for(int m=0;m<16;m++)if((b0.cap[i]&m)==m)b0.ok[m]|=1u<<i;
   }
   runone(b0,F,b,c,sc);
  }
 }
}
int main(){
 for(int m=1;m<16;m++){vector<int>A;buildparts(m,0,A,parts[m]);}
 int n;cin>>n;vector<Ch>C(n);
 for(auto&a:C){
  cin>>a.N>>a.id;for(int&b:a.s)cin>>b;for(int&b:a.a)cin>>b;
  for(int i=0;i<a.N;i++)cin>>a.sup[i];for(int i=0;i<a.N;i++)cin>>a.cap[i];
  for(int m=0;m<16;m++){a.ok[m]=0;for(int j=0;j<a.N;j++)if((a.cap[j]&m)==m)a.ok[m]|=1u<<j;}
 }
 for(int i=0;i<30;i++){int a,b;cin>>a>>b;K[i]=1u<<a|1u<<b;U[i]=a;}
 cin>>n;vector<B>F(n);for(B&i:F){cin>>i;pro[i]=profile(i);}assert(n==8011);for(B&i:Ap)cin>>i;for(B&i:An)cin>>i;for(B&i:Cols)cin>>i;
 cin>>n;assert(n==8);
 for(int k=0;k<n;k++){
  B J;int m;cin>>J>>m;
  for(int i=0;i<m;i++){B a,b;cin>>a>>b;rects[J].emplace_back(a,b);}
 }
 cin>>n;for(idx=0;idx<n;idx++){
  int m;cin>>w>>N>>d>>n0>>ne>>m;vector<int>B0(m);for(int&i:B0)cin>>i;for(B&i:G)cin>>i;for(B&i:Gi)cin>>i;for(int i=0;i<n0;i++)cin>>Inv[i];make7();
  reverse(C.begin(),C.end());reverse(F.begin(),F.end());reverse(B0.begin(),B0.end());
  for(auto&a:C)if(a.N==N){run(a,F,B0);cerr<<"chart "<<a.id<<" N="<<N<<" base-coflow "<<cct<<" small pass "<<after_small<<" live "<<live<<"\n";}
 }
 cerr<<"checked shared common-flow profiles "<<memo.size()<<endl;
 cerr<<"checked realistic physical coflow "<<early<<" then "<<cct<<"\n";
 for(auto [p,n]:CC)cerr<<p.first<<","<<p.second<<":"<<n<<" ";cerr<<"\n";
 cerr<<"dedication prebranches "<<dedication_branches<<" weak branches dropped "<<dedication_pruned<<"\n";
 cerr<<"small-pair raw coupling calls "<<before_small<<" passes "<<after_small<<"\n";
 cerr<<"joint raw support and physical wildcard Hall survivors "<<live<<" ";for(auto [p,n]:SS)cerr<<p.first<<","<<p.second<<":"<<n<<" ";cerr<<"\n";
}
