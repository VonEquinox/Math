#include<bits/stdc++.h>
using namespace std; using U=uint64_t; using N=uint32_t;
static constexpr int B=24; using Bits=array<U,B>;
inline void put(Bits&b,int i){b[i/64]|=U(1)<<(i%64);}
int pop(U x){return __builtin_popcountll(x);} int id(U x){return __builtin_ctzll(x);}
struct Solver{
 int A[30][30],need[3]{},m,lane;
 const U Full=(U(1)<<33)-1;
 vector<U> V,O;
 vector<array<Bits,3>> C;
 array<Bits,33> Q{};
 long long nodes=0,limit;bool cap=false;
 int image[30]; U witness=0;
 Solver(vector<int>&P,vector<N>&Z,long long lim):limit(lim){
  assert(P.size()==33&&Z.size()==30);memset(image,-1,sizeof image);
  for(int i=0;i<30;i++)for(int j=0;j<30;j++){A[i][j]=pop(Z[i]&Z[j]);if(i==0&&j!=0)need[A[i][j]]++;}
  U R[11]{},q[2048]{};
  for(int h=0;h<33;h++)for(int k=0;k<11;k++)if(P[h]>>k&1)R[k]|=U(1)<<h;
  map<U,U> avail;
  for(int x=1;x<2048;x++){
   int b=id(x);q[x]=q[x^(1<<b)] | R[b];
   if(pop(x)>5)continue; U z=Full^q[x];
   if(pop(z)==4)avail[z]|=(Full^z);
   if(pop(z)==5)for(U t=z;t;t&=t-1){U b=t&-t;avail[z^b]|=b;}
  }
  for(auto [z,o]:avail){V.push_back(z);O.push_back(o);}
  m=V.size();if(m>64*B){cap=true;return;}lane=(m+63)/64;
  while(true){
   vector<U> Nv,No;
   for(int i=0;i<m;i++){
    int nn[3]{};for(int j=0;j<m;j++)if(O[i]&O[j]){int h=pop(V[i]&V[j]);if(h<=2)nn[h]++;}
    if(nn[0]>=need[0]&&nn[1]>=need[1]&&nn[2]>=need[2]){Nv.push_back(V[i]);No.push_back(O[i]);}
   }
   if(Nv.size()==V.size())break;
   V.swap(Nv);O.swap(No);m=V.size();lane=(m+63)/64;
  }
  C.resize(m);
  for(int i=0;i<m;i++){
   for(U x=O[i];x;x&=x-1)put(Q[id(x)],i);
   for(int j=0;j<m;j++)if(O[i]&O[j]){int h=pop(V[i]&V[j]);if(h<=2)put(C[i][h],j);}
  }
 }
 Bits universe(U mask){
  Bits z{};
  for(U a=mask;a;a&=a-1){auto &s=Q[id(a)];for(int j=0;j<lane;j++)z[j]|=s[j];}
  return z;
 }
 bool go(N todo,U omit,const array<Bits,30>&dom){
  if(++nodes>limit){cap=true;return false;}
  if(!todo){witness=omit;return true;}
  int p=-1,b=INT_MAX;
  for(N a=todo;a;a&=a-1){int j=id(a),h=0;for(int k=0;k<lane;k++)h+=pop(dom[j][k]);if(h<b){p=j;b=h;if(b<=1)break;}}
  if(!b)return false;
  N rem=todo^(N(1)<<p);
  for(int k=0;k<lane;k++)for(U a=dom[p][k];a;a&=a-1){
   int i=64*k+id(a); U newO=omit&O[i];if(!newO)continue;
   Bits U0{};if(newO!=omit)U0=universe(newO);
   array<Bits,30> child;bool ok=true;
   for(N x=rem;x;x&=x-1){
    int j=id(x);const auto &v=C[i][A[p][j]];U any=0;
    if(newO!=omit)for(int k=0;k<lane;k++){child[j][k]=dom[j][k]&v[k]&U0[k];any|=child[j][k];}
    else for(int k=0;k<lane;k++){child[j][k]=dom[j][k]&v[k];any|=child[j][k];}
    if(!any){ok=false;break;}
   }
   if(ok){image[p]=i;if(go(rem,newO,child))return true;}
   if(cap)return false;
  }
  return false;
 }
 bool run(){
  if(cap||m<30)return false;Bits all{};for(int i=0;i<m;i++)put(all,i);
  array<Bits,30>a;a.fill(all);
  return go((N(1)<<30)-1,Full,a);
 }
};
int main(int argc,char**argv){
 ios::sync_with_stdio(false);
 vector<N>Z(30);for(N&x:Z)cin>>x;int k;
 while(cin>>k){
  vector<int>P(33);for(int&x:P)cin>>x;
  Solver q(P,Z,argc>1?stoll(argv[1]):20000);bool ok=q.run();
  cout<<k<<" "<<(ok?'S':q.cap?'O':'X')<<" "<<q.nodes<<" "<<q.m;
  if(ok){cout<<" "<<q.witness;for(int w:q.image)cout<<" "<<q.V[w];}
  cout<<endl;
 }
}
