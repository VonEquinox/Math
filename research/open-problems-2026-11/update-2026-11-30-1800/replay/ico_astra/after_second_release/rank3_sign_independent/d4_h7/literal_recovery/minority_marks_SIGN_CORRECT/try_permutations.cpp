#include<bits/stdc++.h>
using namespace std;using W=vector<int>;
int main(int argc,char**argv){
 assert(argc==5);ifstream f(argv[1]),k(argv[2]);ofstream o(argv[3]),m(argv[4]);assert(f&&k&&o&&m);
 vector<W>A;W ids;int n,x,t;
 while(k>>t>>x>>n){W a(n);for(int&i:a)k>>i;A.push_back(a);ids.insert(ids.end(),{t,x});}
 vector<bitset<2048>> B(A.size());array<W,2048>L;
 for(int i=0;i<(int)A.size();i++)for(int h:A[i]){B[i].set(h);L[h].push_back(i);}
 vector<array<uint16_t,2048>> X;
 array<int,4>D{0,1,2,3};do {
  array<int,3>E{6,7,8};do{
   for(int r=0;r<2;r++){
    int a[11];
    for(int i=0;i<4;i++)a[i]=1<<D[i];
    for(int i=0;i<3;i++)a[6+i]=1<<E[i];
    a[4]=1<<(4+r);a[5]=1<<(5-r);a[9]=1<<(9+r);a[10]=1<<(10-r);
    array<uint16_t,2048> P;P[0]=0;
    for(int i=1;i<2048;i++)P[i]=P[i&(i-1)]|a[__builtin_ctz(i)];
    X.push_back(P);
   }
  }while(next_permutation(E.begin(),E.end()));
 }while(next_permutation(D.begin(),D.end()));
 assert(X.size()==288);
 vector<pair<int,W>> Z;long long seen=0,hit=0;array<long long,2> st{};
 while(f>>n){
  W C(n);for(int&j:C)f>>j;
  int v=-1,p=-1;
  for(int k=0;k<(int)X.size()&&v<0;k++){
   vector<int> Y;int rare=-1;bitset<2048> Y0;
   for(int a:C){
    int q=X[k][a];Y0.set(q);
    if(rare==-1||L[q].size()<L[rare].size())rare=q;
   }
   for(int i:L[rare])if((Y0&~B[i]).none()){v=i;p=k;break;}
  }
  if(v<0)Z.emplace_back(seen,C);
  else {m<<seen<<" "<<ids[2*v]<<" "<<ids[2*v+1]<<" "<<p<<"\n";++hit;++st[ids[2*v]];}
  ++seen;
 }
 cerr<<"PASS permitted marker-permutation transfers "<<seen<<" -> "<<hit<<" checked old "<<st[0]<<"+"<<st[1]<<" shares; remains "<<Z.size()<<"\n";
 for(auto &[i,C]:Z){o<<i<<" "<<C.size();for(int n:C)o<<" "<<n;o<<"\n";}
}
