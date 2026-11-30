#include <iostream>
#include <vector>
#include <array>
#include <map>
#include <unordered_map>
#include <algorithm>
#include <set>
#include <numeric>
#include <cassert>
#include <cstdint>
using namespace std;using B=uint32_t;using Arr=array<B,10>;
const B FULL=(1u<<30)-1;int fst(B x){assert(x);return __builtin_ctz(x);}int pc(B x){return __builtin_popcount(x);}
struct Ch{int N,id,s[4],a[10],cap[25];B sup[25];};
vector<Ch>C;const Ch*T;
struct In{int w,N,d,n,ne;B G[30],Gi[30],R[26],L[26];};
vector<In>Is;const In*I;
B Ap[30],An[30],D[10],can[26],cols[30];int b0,ver[26],cap[26];
long long nodes=0,term=0,matchtrials=0,rkcall=0;
unordered_map<uint64_t,B> AllMemo;
bool deep=false;
B trim(B h,B d){
 B z=h^1;
 while(z!=h){
  z=h;
  for(B r=FULL^d;r;r&=r-1){
   int j=fst(r);if(!(h&Ap[j]))h&=~An[j];if(!(h&An[j]))h&=~Ap[j];
  }
 }
 for(B t=d;t;t&=t-1){int j=fst(t);if(!(h&(Ap[j]|An[j])))return 0;}
 return h;
}
using Z=__int128_t;
Z gcd128(Z a,Z b){if(a<0)a=-a;if(b<0)b=-b;while(b){Z u=a%b;a=b;b=u;}return a;}
using Vec=array<Z,32>;
Vec row(int j){Vec h{};for(int i=0;i<32;i++)h[i]=int((Ap[j]>>i)&1)-int((An[j]>>i)&1);return h;}
const array<Vec,30> getrows(){array<Vec,30>A;for(int i=0;i<30;i++)A[i]=row(i);return A;}
array<Vec,30>A;

bool active(B h,B d){
 if(!h)return false;
 ++rkcall;
 int I[32],m=0;for(int k=31;k>=0;k--)if(h>>k&1)I[m++]=k;
 array<Z,32> M[30]{};int n=0,k0=0;
 for(int j=29;j>=0;j--)if(!(d>>j&1)){for(int k=0;k<m;k++)M[n][k]=A[j][I[k]];++n;}
 k0=n;
 for(int j=29;j>=0;j--)if(d>>j&1){for(int k=0;k<m;k++)M[n][k]=A[j][I[k]];++n;}
 assert(n==30);
 Z old=1;int r=0;
 for(int k=0;k<m;k++){
  int u=r;while(u<k0&&!M[u][k])++u;
  if(u==k0)continue;
  swap(M[u],M[r]);Z p=M[r][k];
  for(int y=r+1;y<n;y++){
   Z v=M[y][k];
   for(int x=k+1;x<m;x++){
    Z a=p*M[y][x]-v*M[r][x];assert(a%old==0);M[y][x]=a/old;
   }
   M[y][k]=0;
  }
  old=p;++r;
 }
 for(int i=k0;i<n;i++)if(none_of(M[i].begin(),M[i].begin()+m,[](Z x){return x!=0;}))return false;
 return true;
}
B allowed(B h,int i){
 B z=trim(h,D[i]);if(!z)return 0;
 uint64_t key=((uint64_t)z<<30)|D[i];
 auto a=AllMemo.find(key);if(a!=AllMemo.end())return a->second;
 return AllMemo.emplace(key,active(z,D[i])?z:0).first->second;
}
bool hall(const B*E,B free){
 ++matchtrials;
 int M[25];fill(M,M+T->N,-1);
 for(int start=I->n-1;start>=0;start--)if(free>>start&1){
  B pos=1u<<start,rs=0;int par[25];fill(par,par+T->N,-1);
  int have=-1;
  while(pos&&have<0){
   int a=fst(pos);pos&=pos-1;
   for(B b=E[a]&~rs;b;b&=b-1){
    int j=fst(b);rs|=1u<<j;par[j]=a;
    if(M[j]<0){have=j;break;}
    pos|=1u<<M[j];
   }
  }
  if(have<0)return false;
  while(true){
   int u=par[have],next=-1;
   for(int v=0;v<T->N;v++)if(M[v]==u){next=v;break;}
   M[have]=u;
   if(next<0){assert(u==start);break;}
   have=next;
  }
 }
 return true;
}
bool chain(Arr R,B free,B unused,B past,int*ret){
 nodes++;
 if(!free){term++;return true;}
 B E[26]={},SC[26]={};
 int best=-1,c=100;
 for(B y=free;y;y&=y-1){
  int p=fst(y);B RR[10];
  for(int j=0;j<10;j++)RR[j]=allowed(R[j]&I->R[p],j);
  for(B a=can[p]&unused;a;a&=a-1){
   int q=fst(a);B z=0;bool ok=true;
   for(B s=T->sup[q];s;s&=s-1){
    int i=fst(s);if(!RR[i]){ok=false;break;}z|=RR[i];
   }
   if(ok&&!(I->L[p]&~z))E[p]|=1u<<q;
  }
  if(!E[p])return false;
  int z=pc(E[p])*2+(cap[p]==0);
  if((deep||cap[p])&&z<=c){best=p;c=z;}
 }
 if(!hall(E,free))return false;
 if(best<0){term++;return true;}
 for(B t=E[best];t;t&=t-1){
  int c=fst(t);Arr newR=R;B k=T->sup[c],u=0;
  for(B s=k;s;s&=s-1){int i=fst(s);newR[i]=allowed(R[i]&I->R[best],i);}
  bool good=true;
  ret[best]=c;
  for(B y=past;y;y&=y-1){
   int p=fst(y);if(!(T->sup[ret[p]]&k))continue;
   B r0=0;for(B s=T->sup[ret[p]];s;s&=s-1)r0|=newR[fst(s)];
   if(I->L[p]&~r0){good=false;break;}
  }
  if(good&&chain(newR,free^(1u<<best),unused^(1u<<c),past|(1u<<best),ret))return true;
  ret[best]=-1;
 }
 return false;
}

const In*Orig;In Cur;
B FH[4];int req[26];long long cases=0;
vector<vector<int>> parts[16];
void mkparts(B x,vector<int>&L,vector<vector<int>>&W){
 if(!x){W.push_back(L);return;}
 B b=x&-x,y=x^b;
 for(B v=y;;v=(v-1)&y){
  L.push_back(v|b);mkparts(y^v,L,W);L.pop_back();if(!v)break;
 }
}
bool attempt(const Arr&R,int used){
 ++cases;
 const int old=Cur.n;
 while(Cur.n<T->N+1){Cur.R[Cur.n]=~0u;Cur.L[Cur.n]=0;req[Cur.n++]=0;}
 fill(can,can+26,0);
 for(int p=0;p<Cur.n;p++){
  cap[p]=req[p];
  if(p==b0)continue;
  B U=0;
  for(int c=0;c<T->N;c++)if((T->cap[c]&cap[p])==cap[p])U|=1u<<c;
  can[p]=U;
 }
 int R0[26];fill(R0,R0+26,-1);
 bool z=chain(R,((1u<<Cur.n)-1)^(1u<<b0),(1u<<T->N)-1,0,R0);
 Cur.n=old;
 return z;
}
bool split_rec(const Arr&R,int p,int spare){
 while(p<Orig->ne&&(p==b0||pc(req[p])<2))p++;
 if(p==Orig->ne||!spare)return attempt(R,spare);
 int v=req[p];
 for(auto&g:parts[v]){
  int t=g.size()-1;if(t>spare)continue;
  req[p]=g[0];int j=Cur.n;
  for(unsigned u=1;u<g.size();u++){
   Cur.R[Cur.n]=Cur.R[p];Cur.L[Cur.n]=Cur.L[p];req[Cur.n++]=g[u];
  }
  if(split_rec(R,p+1,spare-t))return true;
  Cur.n=j;
 }
 req[p]=v;
 return false;
}
void subsets(vector<B>&Z,B a,B p,int d){
 if(d<=0)return;
 for(;a;a&=a-1){
  B x=a&-a;Z.push_back(p|x);subsets(Z,a^x,p|x,d-1);
 }
}
bool whole(const Arr&R){
 B x=0;
 for(int p=0;p<4;p++)for(B b=FH[p];b;b&=b-1){
  if(pc(Orig->G[fst(b)])==2)x|=1u<<fst(b);
 }
 vector<B> ex{0};
 subsets(ex,x,0,Orig->d);
 for(B e:ex){
  Cur=*Orig;I=&Cur;fill(req,req+26,0);
  if(Orig->d)for(int j=Orig->ne;j<Orig->n;j++)Cur.L[j]=0;
  for(int i=0;i<4;i++)for(B h=FH[i];h;h&=h-1){
   int j=fst(h);if(e>>j&1){Cur.R[Cur.n]=cols[j];Cur.L[Cur.n]=0;req[Cur.n++]=1<<i;}
   else for(B p=Orig->G[j];p;p&=p-1)req[fst(p)]|=1<<i;
  }
  if(split_rec(R,0,Orig->d-pc(e)))return true;
 }
 return false;
}
int main(int ac,char**av){
 deep=ac>1;
 int n;cin>>n;C.resize(n);
 for(auto&c:C){cin>>c.N>>c.id;int unused_tag,unused_wset;cin>>unused_tag>>unused_wset;int s;for(int i=0;i<4;i++)cin>>c.s[i];for(int&i:c.a)cin>>i;for(int i=0;i<c.N;i++)cin>>c.sup[i];for(int i=0;i<c.N;i++)cin>>c.cap[i];}
 for(int i=0;i<60;i++){int s;cin>>s;}
 cin>>n;for(int i=0;i<n;i++){B s;cin>>s;}
 for(B&i:Ap)cin>>i;for(B&i:An)cin>>i;for(B&i:cols)cin>>i;
 A=getrows();
 cin>>n;Is.resize(n);
 for(auto&I:Is){
  int m;cin>>I.w>>I.N>>I.d>>I.n>>I.ne>>m;for(int i=0;i<m;i++){int s;cin>>s;}
  for(B&i:I.G)cin>>i;for(B&i:I.Gi)cin>>i;for(int i=0;i<I.n;i++)cin>>I.R[i];for(int i=0;i<I.n;i++)cin>>I.L[i];
 }
 for(int m=1;m<16;m++){vector<int>L;mkparts(m,L,parts[m]);}
 int m;cin>>m;map<int,int>seen,lives;
 while(m--){
  if(m%1000==0)cerr<<"remaining chart roles "<<m<<" nodes "<<nodes<<" exact Bareiss calls "<<rkcall<<" live "<<term<<"\n";
  int k,w,N,d,ti;cin>>k>>w>>N>>d>>ti>>b0>>FH[3]>>FH[0]>>FH[1]>>FH[2];
  Orig=&Is[k];T=&C[ti];assert(Orig->N==T->N&&Orig->w==w&&Orig->d==d&&N==T->N);seen[k]++;
  Arr R;bool ok=true;
  for(int j=0;j<10;j++){
   D[j]=0;
   for(int p=0;p<4;p++)if(!(T->a[j]>>p&1))D[j]|=FH[p];
   R[j]=allowed(~0u,j);if(!R[j]){ok=false;break;}
  }
  if(!ok||!whole(R))continue;
  lives[k]++;cout<<k<<" "<<ti<<" "<<b0<<" "<<FH[3]<<" "<<FH[0]<<" "<<FH[1]<<" "<<FH[2]<<"\n";
 }
 for(auto[k,a]:seen)cerr<<"inventory "<<k<<" candidates "<<a<<" live "<<lives[k]<<"\n";
 cerr<<"total recursive nodes "<<nodes<<" exact rank checks "<<rkcall<<" Hall calls "<<matchtrials<<" live terminal "<<term<<"\n";
}
