#include <bits/stdc++.h>
using namespace std;using W=uint32_t;static constexpr int B=4;using Bits=array<uint64_t,B>;
int count(Bits x){int s=0;for(auto z:x)s+=__builtin_popcountll(z);return s;}
void putbit(Bits&x,int i){x[i/64]|=1ull<<(i%64);}
bool only0(Bits x){return (x[0]|x[1]|x[2]|x[3])==0;}
struct Solve{
 vector<W> V;
 vector<array<Bits,3>> comp;
 int A[30][30],deg[3]{};
 long long n=0,lim;bool cap=false;
 int image[30];
 Solve(vector<W>&v,vector<W>&z,long long L):V(v),lim(L){
  assert(V.size()<=B*64);
  memset(image,-1,sizeof image);
  for(int i=0;i<30;i++)for(int j=0;j<30;j++){A[i][j]=__builtin_popcount(z[i]&z[j]);if(i!=j){assert(A[i][j]>=0&&A[i][j]<=2);if(i==0)deg[A[i][j]]++;}}
  for(int i=1;i<30;i++){int d[3]{};for(int j=0;j<30;j++)if(i!=j)d[A[i][j]]++;assert(equal(d,d+3,deg));}
 }
 bool go(W todo,array<Bits,30>&d){
  if(++n>lim){cap=true;return false;}
  if(!todo)return true;
  int p=__builtin_ctz(todo),sz=count(d[p]);for(W m=todo;m;m&=m-1){int q=__builtin_ctz(m),k=count(d[q]);if(k<sz){p=q;sz=k;if(sz<=1)break;}}
  if(!sz)return false;
  W rem=todo^(W(1)<<p);
  for(int k=0;k<B;k++)for(uint64_t opts=d[p][k];opts;opts&=opts-1){
   int i=64*k+__builtin_ctzll(opts); array<Bits,30> e;bool ok=true;
   for(W m=rem;m;m&=m-1){int q=__builtin_ctz(m);const auto &f=comp[i][A[p][q]];for(int b=0;b<B;b++) e[q][b]=d[q][b]&f[b]; if(only0(e[q])){ok=false;break;}}
   if(ok){image[p]=i;if(go(rem,e))return true;}
   if(cap)return false;
  }
  return false;
 }
 bool run(){
  while(true){vector<W>w;
   for(W x:V){int c[3]{};for(W y:V){int t=__builtin_popcount(x&y);if(t<=2)c[t]++;}
    if(c[0]>=deg[0]&&c[1]>=deg[1]&&c[2]>=deg[2])w.push_back(x);}
   if(w.size()==V.size())break;V.swap(w);
  }
  if(V.size()<30)return false;
  int m=V.size();comp.resize(m);Bits all{};
  for(int i=0;i<m;i++){putbit(all,i);for(int j=0;j<m;j++){int t=__builtin_popcount(V[i]&V[j]);if(t<=2)putbit(comp[i][t],j);}}
  array<Bits,30> d;d.fill(all);
  return go((W(1)<<30)-1,d);
 }
};
int main(int argc,char** argv){ios::sync_with_stdio(false);
 W P;cin>>P;vector<W>N(30);for(W&x:N)cin>>x;int id,k;W s;
 while(cin>>id>>s>>k){vector<W>Z(k);for(W&z:Z)cin>>z;
 Solve so(Z,N,argc>1?stoll(argv[1]):100000);bool ok=so.run();
 cout<<id<<" "<<(ok?'S':so.cap?'O':'X')<<" "<<so.n<<" "<<so.V.size();if(ok)for(int x:so.image)cout<<" "<<so.V.at(x);cout<<endl;}
}
