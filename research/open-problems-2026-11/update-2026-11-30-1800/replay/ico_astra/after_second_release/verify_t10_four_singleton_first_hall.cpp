#include <iostream>
#include <vector>
#include <array>
#include <algorithm>
#include <map>
#include <set>
#include <cassert>
#include <cstdint>
using namespace std;using B=uint32_t;
int pc(B x){return __builtin_popcount(x);}int fst(B x){return __builtin_ctz(x);}
struct Ch{int N,id,s[4],a[10],cap[21];B sup[21],ok[16];};
struct Opt{B m,nodes;int k,e;};
B K[30],G[30],Gi[30],Ap[30],An[30],Cols[30],Inv[22];int U[30];
int N,d,w,idx,n0,ne;const B FULL=(1u<<30)-1;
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

bool match(const vector<B>&C){
 if(C.size()>unsigned(N))return false;
 int owner[21];fill(owner,owner+N,-1);
 for(int t=C.size()-1;t>=0;t--){
  B todo=1u<<t,seen=0;int origin[21];fill(origin,origin+N,-1);int land=-1;
  while(todo&&land<0){
   int i=fst(todo);todo&=todo-1;
   for(B q=C[i]&~seen;q;q&=q-1){
    int j=fst(q);seen|=1u<<j;origin[j]=i;
    if(owner[j]<0){land=j;break;}
    todo|=1u<<owner[j];
   }
  }
  if(land<0)return false;
  while(true){
   int x=origin[land],old=-1;
   for(int j=0;j<N;j++)if(owner[j]==x){old=j;break;}
   owner[land]=x;
   if(old<0){assert(x==t);break;}
   land=old;
  }
 }
 return true;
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
bool test(const Ch&h,int b,int c,array<Opt,3> fo,B Fadv){
 B FA[4]={fo[0].m,fo[1].m,fo[2].m,1u<<c},AA[10],U0[10];
 for(int i=0;i<10;i++){
  AA[i]=0;for(int k=0;k<4;k++)if(!(h.a[i]>>k&1))AA[i]|=FA[k];
  U0[i]=trim(~0u,AA[i]);if(!U0[i])return false;
 }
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
 for(int i=0;i<n0;i++)if(i!=b){CC[i]=sup_test(Inv[i],i<ne);if(!CC[i])return false;}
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
      B q=sup_test(Cols[j],false)&h.ok[1<<i];if(!q){ok=false;break;}M.push_back(q);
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
void run(const Ch&h,const vector<B>&F,const vector<int>&B0){
 for(int b:B0)for(int c=0;c<30;c++){
  int sc=need(1u<<c,b,h.s[3]);if(sc>d)continue;
  int mx[3]={};array<vector<Opt>,3>O;
  for(B x:F){
   int k=pc(x);if(x>>c&1||!pure(x|(1u<<c)))continue;
   B node=0;for(B y=x;y;y&=y-1)node|=K[fst(y)];
   bool sq=square(x,b);
   for(int i=0;i<3;i++){
    int n=h.s[i];
    if(k>min(5,n+1)||(k>n&&!sq))continue;
    int t=need(x,b,n);if(t+sc>d)continue;
    O[i].push_back({x,node,k,t});mx[i]=max(mx[i],k);
   }
  }
  if(mx[0]+mx[1]+mx[2]<10)continue;
  for(auto y:O[1])for(auto a:O[0]){
   if(a.m&y.m||a.e+y.e+sc>d||a.k+y.k+mx[2]<10)continue;
   for(auto z:O[2]){
    if((a.m|y.m)&z.m||a.e+y.e+z.e+sc>d||a.k+y.k+z.k<10||((a.nodes|y.nodes|z.nodes|K[c])!=63))continue;
    CC[{N,d}]++;cct++;B Fadv=0;
    for(B t=a.m|y.m|z.m|(1u<<c);t;t&=t-1)if(pc(G[fst(t)])==2)Fadv|=1u<<fst(t);
    if(!test(h,b,c,{a,y,z},Fadv))continue;
    SS[{N,d}]++;live++;
    cout<<idx<<" "<<w<<" "<<N<<" "<<d<<" "<<h.id<<" "<<b<<" "<<c<<" "<<a.m<<" "<<y.m<<" "<<z.m<<" "<<sc<<" "<<a.e<<" "<<y.e<<" "<<z.e<<"\n";
   }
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
 cin>>n;vector<B>F(n);for(B&i:F)cin>>i;for(B&i:Ap)cin>>i;for(B&i:An)cin>>i;for(B&i:Cols)cin>>i;
 cin>>n;for(idx=0;idx<n;idx++){
  int m;cin>>w>>N>>d>>n0>>ne>>m;vector<int>B0(m);for(int&i:B0)cin>>i;for(B&i:G)cin>>i;for(B&i:Gi)cin>>i;for(int i=0;i<n0;i++)cin>>Inv[i];
  for(auto a=C.rbegin();a!=C.rend();++a)if(a->N==N)run(*a,F,B0);
 }
 cerr<<"checked support only joint legal physical singleton assignments "<<cct<<"\n";
 for(auto [p,n]:CC)cerr<<p.first<<","<<p.second<<":"<<n<<" ";cerr<<"\n";
 cerr<<"joint raw support and physical wildcard Hall survivors "<<live<<" ";for(auto [p,n]:SS)cerr<<p.first<<","<<p.second<<":"<<n<<" ";cerr<<"\n";
}
