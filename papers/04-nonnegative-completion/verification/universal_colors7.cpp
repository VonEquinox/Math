// A color class is exactly the observed edge set of an induced star-forest
// rectangle if every disjoint pair of its cells has both cross-corners missing.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
using U=uint64_t;
inline int pop(U a){return __builtin_popcountll(a);}
inline int lsb(U a){return __builtin_ctzll(a);}
int main(int argc,char**argv){
 int p=atoi(argv[1]),q=atoi(argv[2]),r=atoi(argv[3]);int nsh=0,good=0;string line;
 while(getline(cin,line)){if(line.empty())continue;++nsh;istringstream s(line);vector<int> cs(q),rows(p),ei,ej;
  for(int j=0;j<q;j++){s>>cs[j];for(int i=0;i<p;i++)if(cs[j]>>i&1){rows[i]|=1<<j;ei.push_back(i);ej.push_back(j);}}
  int n=ei.size();assert(n<64);U all=(1ULL<<n)-1;vector<U> adj(n),forbid(n);vector<int> col(n,-1),ans;
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(ei[i]!=ei[j]&&ej[i]!=ej[j]&&(((rows[ei[i]]>>ej[j])&1)||((rows[ei[j]]>>ej[i])&1))){adj[i]|=1ULL<<j;adj[j]|=1ULL<<i;}
  auto solve=[&](auto&& f,U rem,int used)->bool{
    if(!rem){ans=col;return true;}
    U a=rem;int b=-1,best=-1;while(a){int i=lsb(a);a&=a-1;int cnt=pop(forbid[i]);if(cnt==r)return false;int key=32*cnt+pop(adj[i]&rem);if(key>best){best=key;b=i;}}
    U available=((1ULL<<min(r,used+1))-1)&~forbid[b];
    while(available){int c=lsb(available);available&=available-1;col[b]=c;U add=0,t=rem&adj[b];
      while(t){int h=lsb(t);t&=t-1;if(!(forbid[h]>>c&1)){forbid[h]|=1ULL<<c;add|=1ULL<<h;}}
      bool ok=f(f,rem^(1ULL<<b),max(used,c+1));
      while(add){int h=lsb(add);add&=add-1;forbid[h]^=1ULL<<c;}
      if(ok)return true;col[b]=-1;
    }return false;
  };
  if(!solve(solve,all,0)){cout<<line<<'\n';continue;}
  ++good;
  // Independently replay every reported color as a rectangle from its endpoints,
  // recompute all observed cells there and verify no edge has two nonleaf ends.
  for(int k=0;k<r;k++){int I=0,J=0;for(int e=0;e<n;e++)if(ans[e]==k){I|=1<<ei[e];J|=1<<ej[e];}
   for(int e=0;e<n;e++){bool hit=(I>>ei[e]&1)&&(J>>ej[e]&1);assert(hit==(ans[e]==k));if(hit)assert(pop(J&rows[ei[e]])==1||pop(I&cs[ej[e]])==1);}
  }
 }
 cerr<<"all-shape conflict coloring: "<<good<<"/"<<nsh<<" remainder "<<nsh-good<<"\n";
}
