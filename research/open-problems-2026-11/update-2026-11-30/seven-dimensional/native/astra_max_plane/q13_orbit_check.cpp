// Standalone independent validation of a complete k=13 defect-profile list.
// Checks every permutation of labels, pairwise nonisomorphism, exact labelled counts.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
long long binom(int n,int k){long long v=1;for(int i=1;i<=k;++i)v=v*(n-i+1)/i;return v;}
int main(int ac,char**av){
 if(ac!=2)return 1;vector<array<uint8_t,128>> tg;array<int,7> g{0,1,2,3,4,5,6};
 do{array<uint8_t,128>a{};for(int m=0;m<128;++m)for(int j=0;j<7;++j)if(m&(1<<j))a[m]|=1<<g[j];tg.push_back(a);}while(next_permutation(g.begin(),g.end()));
 ifstream f(av[1]);set<uint64_t> canon;string line;long long cnt[5]{},nc[5]{};
 while(getline(f,line)){istringstream in(line);int id,a;in>>id;vector<int> v;int d=0;while(in>>a){assert(a>0&&a<128);int s=__builtin_popcount((unsigned)a);if(s==2)++d;else assert(s==3);v.push_back(a);}
  assert((int)v.size()+d==9);map<uint64_t,int> freqs;for(auto&p:tg){array<uint8_t,9> z{};for(int i=0;i<(int)v.size();++i)z[i]=p[v[i]];sort(z.begin(),z.end());uint64_t k=0;for(int i=0;i<9;++i)k=(k<<7)|z[i];++freqs[k];}
  assert(canon.insert(freqs.begin()->first).second);for(auto[h,n]:freqs)assert(n*(int)freqs.size()==5040);
  ++nc[d];cnt[d]+=freqs.size();
 }
 for(int d=0;d<=4;++d)cout<<d<<" "<<nc[d]<<" "<<cnt[d]<<"\n";
}
