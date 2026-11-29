#define main unused_anchors19
#include "t11_q16_anchors19.cpp"
#undef main
#include "t11_active_exact.hpp"
#include <set>
struct Typ{B prim,raw;Q cov;};
vector<Typ>T;
vector<pair<B,B>>C;
unordered_map<B,bool>sqcache;
unordered_map<uint64_t,bool>ak;
B touchs[32];
Q Full=(Q(1)<<84)-1;
using X=array<B,11>;
using J=array<int,8>;
const int shape[19][3]={
 {0,2,-1},{0,3,-1},{0,4,-1},{0,5,-1},{1,2,-1},{1,3,-1},{1,4,-1},{1,5,-1},
 {6,7,-1},{6,8,-1},{9,10,-1},
 {2,7,9},{2,8,9},{3,7,9},{3,8,9},{4,7,9},{4,8,9},{5,7,9},{5,8,9}
};
B SS[30],RR[182];
B W0[11],demand[11];
long long nsk=0,termin=0,checku=0,checks=0,icheck=0;
long long callsDetail=0,maxc=0;
bool ext(B r,B d){
 uint64_t k=(uint64_t(r)<<32)|d;
 auto v=ak.find(k);if(v!=ak.end())return v->second;
 if(ak.size()>3000000)ak.clear();
 return ak[k]=active(r,d);
}
B touch(B m){B q=0;for(;m;m&=m-1)q|=touchs[__builtin_ctz(m)];return q;}
bool sq(int i,int j,int k,int l){ // terms by rows
 B a=T[i].prim,b=T[j].prim,c=T[k].prim,d=T[l].prim;
 B p=a|d,n=b|c;if(p==n)return true;
 if(p>n)swap(p,n);
 B key=(p<<16)|n;
 auto it=sqcache.find(key);if(it!=sqcache.end())return it->second;
 B v=p&~n,w=n&~p;
 for(auto [r,s]:C)if((r&p)==r&&(s&n)==s){v&=~r;w&=~s;if(!(v|w))break;}
 return sqcache[key]=!(v|w);
}
bool consistency(const X&R,const J&A){
 for(int k=0;k<19;k++){
  if(k>=11&&A[k-11]<0)continue;
  B s=0;for(int i:shape[k])if(i>=0)s|=R[i];
  B t=k<11?W0[k]:T[A[k-11]].raw;
  if((s&t)!=t)return false;
 }
 return true;
}
bool put(X&R,J&A,int id,int u,bool ex){
 B r=T[u].raw;B b=0;
 for(int i:shape[id+11])b|=R[i];
 if((r&b)!=r)return false;
 for(int i:shape[id+11]){
  R[i]&=r;
  if((touch(R[i])&demand[i])!=demand[i])return false;
  if(ex&&!ext(R[i],demand[i]))return false;
 }
 A[id]=u;
 for(int j=0;j<4;j++)if(j!=id/2&&A[2*j]>=0&&A[2*j+1]>=0&&A[id^1]>=0){
  if(!sq(A[2*j],A[2*j+1],A[id&~1],A[(id&~1)+1]))return false;
 }
 return consistency(R,A);
}
unordered_map<Q,int,H> failed;
bool solve(Q left,const X&R,const J&A){
 if(!left)return true;
 ++callsDetail;
 int open=count(A.begin(),A.end(),-1);
 if(!open||pc(left&marks)>open)return false;
 array<vector<int>,8>D{};
 B ct[84]={};Q cover=0;
 bool tight=pc(left&marks)==open;
 for(int r=0;r<8;r++)if(A[r]<0)for(int u=0;u<int(T.size());u++){
  Q s=left&T[u].cov;if(!s||tight&&!(s&marks))continue;
  X R0=R;J A0=A;
  if(!put(R0,A0,r,u,false))continue;
  cover|=s;D[r].push_back(u);
  for(int g=0;g<84;g++)if(s>>g&1)ct[g]++;
 }
 if((cover&left)!=left)return false; 
 int j=-1;
 for(int i=0;i<84;i++)if(left>>i&1&&(j<0||ct[i]<ct[j]))j=i;
 for(int q=0;q<8;q++)for(auto u:D[q])if(T[u].cov>>j&1){
  X R0=R;J A0=A;
  if(!put(R0,A0,q,u,true))continue;
  if(solve(left&~T[u].cov,R0,A0))return true;
 }
 return false;
}
int main(int argc,char**argv){
 setup();
 for(int i=0;i<32;i++)for(int j=0;j<30;j++)if(AA[j][i])touchs[i]|=1u<<j;
 for(auto&r:SS)cin>>r;for(auto&r:RR)cin>>r;
 marks=read();int n;cin>>n;T.resize(n);
 for(auto &u:T){cin>>u.prim>>u.raw;u.cov=read();}
 cin>>n;
 while(n--){B a,b;cin>>a>>b;C.emplace_back(a,b);C.emplace_back(b,a);}
 cin>>n;
 int lim=argc>1?stoi(argv[1]):n;
 long long initial=0,states=0,ex=0;
 for(int c=0;c<n&&c<lim;c++){
  int id;B d,f,modes;cin>>id>>d>>f>>modes;Q covered=read();
  int a[8];
  for(int i=0;i<8;i++)cin>>a[i];
  for(int j=0;j<4;j++) W0[j]=RR[a[2*j]],W0[j+4]=RR[a[2*j+1]];
  for(B b=modes;b;b&=b-1){
   int C0=__builtin_ctz(b),B0=__builtin_ctz(d^ (1u<<C0)),B1=__builtin_ctz(d^(1u<<C0)^(1u<<B0));
   W0[8]=SS[B0];W0[9]=SS[B1];W0[10]=SS[C0];
   for(int i=0;i<11;i++)demand[i]=(i<6)?d:(i<9?(f|(1u<<C0)):(f|(1u<<B0)|(1u<<B1)));
   ++initial;
   X X0;X0.fill(~B(0));J J0;J0.fill(-1);
   for(int i=0;i<11;i++)for(int j:shape[i])if(j>=0)X0[j]&=W0[i];
   bool ok=consistency(X0,J0);
   for(int j=0;j<11&&ok;j++)ok=ext(X0[j],demand[j]);
   if(!ok)continue;
   ++states;
   auto prev=callsDetail;
   if(solve(Full&~covered,X0,J0)){
    ++ex;cout<<id<<" "<<C0<<" "<<callsDetail-prev<<"\n";
   }
   maxc=max(maxc,callsDetail-prev);
  }
  if(c%10000==0)cerr<<"q16 joint complete more short "<<c<<" init "<<initial<<" states "<<states<<" DFS "<<callsDetail<<" max "<<maxc<<" open "<<ex<<"\n";
 }
 cerr<<"q16 joint END all "<<n<<" init "<<initial<<" states "<<states<<" DFS "<<callsDetail<<" max "<<maxc<<" open "<<ex<<"\n";
}
