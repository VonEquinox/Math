// Full automorphisms of the fixed cut graph preserve type histogram and ALL
// true solutions. Intersecting the permissible columns with all of its images
// therefore cannot remove a column present in a true solution. This NEVER
// demands that one individual solution be invariant.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U a){return __builtin_popcountll(a);}
struct Perm{array<array<U,256>,8> b;U go(U x)const{U r=0;for(int i=0;i<8;i++,x>>=8)r|=b[i][x&255];return r;}};
struct C{int g,o;vector<int>t,n;vector<vector<int>>js;};
int main(int ac,char**av){string pre=av[1];ifstream fg(pre+".graphs");int g,m,e,o,n;map<int,int>G;while(fg>>g>>m>>e>>o>>n){G[g]=m;for(int r=0;r<63;r++){int d;fg>>d;}}
 vector<U>A;unordered_map<U,int>rev;{ifstream f("nonedge.bin",ios::binary);U a;while(f.read((char*)&a,8)){rev[a]=A.size();A.push_back(a);}}
 vector<int> v,E;int ix[128]{},ei[128]{};for(int s=1;s<128;s++)if(pc(s)<=3){ix[s]=v.size();v.push_back(s);}for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){int s=(1<<i)|(1<<j);ei[s]=E.size();E.push_back(s);}
 ifstream f(av[2]);vector<C>cs;map<int,vector<int>>idx;while(f>>g>>o>>n){C a{g,o};for(int i=0;i<n;i++){int t,c,k;f>>t>>c>>k;assert(t<1000);a.t.push_back(t);a.n.push_back(c);a.js.emplace_back(k);}for(auto&J:a.js)for(int&j:J)f>>j;idx[g].push_back(cs.size());cs.push_back(move(a));}
 vector<int>orb(A.size()),cnt;vector<vector<int>>mem;int pass=0;long long nb=0,ns=0;ofstream out(av[3]);
 for(auto&[gg,ids]:idx){
  vector<Perm> gps;array<int,7>p={0,1,2,3,4,5,6};do{int im=0;for(int z=G[gg];z;z&=z-1){int edge=E[__builtin_ctz(z)];int pp=0;for(int i=0;i<7;i++)if(edge>>i&1)pp|=1<<p[i];im|=1<<ei[pp];}if(im!=G[gg])continue;
   Perm tr{};for(int j=0;j<63;j++){int s=v[j],b=0;for(int i=0;i<7;i++)if(s>>i&1)b|=1<<p[i];if(pc(b)>3)b^=127;tr.b[j/8][1<<(j%8)]=1ull<<ix[b];}
   for(auto&b:tr.b)for(int k=1;k<256;k++){int low=k&-k;b[k]=b[low]|b[k^low];}gps.push_back(move(tr));
  }while(next_permutation(p.begin(),p.end()));
  fill(orb.begin(),orb.end(),-1);mem.clear();for(int i:ids)for(auto&b:cs[i].js)for(int j:b)if(orb[j]<0){vector<int>z;z.reserve(gps.size());for(auto&p:gps){auto it=rev.find(p.go(A[j]));assert(it!=rev.end());z.push_back(it->second);}sort(z.begin(),z.end());z.erase(unique(z.begin(),z.end()),z.end());int k=mem.size();for(int a:z){assert(orb[a]<0);orb[a]=k;}mem.push_back(move(z));}
  for(int i:ids){auto&c=cs[i];bool good=true;for(auto&b:c.js){nb+=b.size();cnt.assign(mem.size(),0);for(int j:b)cnt[orb[j]]++;b.erase(remove_if(b.begin(),b.end(),[&](int j){return cnt[orb[j]]!=mem[orb[j]].size();}),b.end());if(!b.size())good=false;};
   if(!good)continue;pass++;out<<c.g<<" "<<c.o<<" "<<c.t.size();for(int k=0;k<(int)c.t.size();k++)out<<" "<<c.t[k]<<" "<<c.n[k]<<" "<<c.js[k].size();for(auto&b:c.js)for(int j:b)out<<" "<<j,ns++;out<<endl;
  }
 }
 cout<<"TOTAL "<<cs.size()<<" -> "<<pass<<" complete automorphism-core profiles; "<<nb<<" to "<<ns<<" candidate occurrences"<<endl;return 0;}
