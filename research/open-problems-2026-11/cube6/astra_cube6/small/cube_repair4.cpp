// Repair a genuine one-missing-hit M-multiset by replacing 2 or 3 planes.
// All 223559 distinct maximal real supports, including cuts, may replace them.
// This program can only certify positive constructions; a local negative is just that.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U a){return __builtin_popcountll(a);}vector<U> A;vector<int> pts;
vector<vector<int>>single;unordered_map<U,vector<int>> cachecand;unordered_map<U,int> cachehit;int n=0;
vector<int> cachedc(U must){
 auto it=cachecand.find(must);if(it!=cachecand.end())return it->second;
 vector<int> out;
 if(!must){out.resize(A.size());iota(out.begin(),out.end(),0);}else{
  int i=__builtin_ctzll(must);for(U p=must;p;p&=p-1){int k=__builtin_ctzll(p);if(single[k].size()<single[i].size())i=k;}
  for(int k:single[i])if((A[k]&must)==must)out.push_back(k);
 }
 if(cachecand.size()<12000&&out.size()<10000)cachecand[must]=out;
 return out;
}
int fill(U need){if(!need)return 0;auto it=cachehit.find(need);if(it!=cachehit.end())return it->second;int ix=__builtin_ctzll(need);
 // A necessary condition for a real affine hyperplane: solve x·s=1 over GF(17).
 // A quick negative is sound: any possible plane can be enlarged to a maximal
 // primitive plane with denominator at most14, hence maps to GF(17). We never
 // infer a witness from modular consistency alone.
 alignas(64) static int inv[17]={0,1,9,6,13,7,3,5,15,2,12,14,10,4,11,8,16};
 unsigned char bas[6][7]{};for(U p=need;p;p&=p-1){int j=__builtin_ctzll(p);int S=pts[j];if(S&64)S^=127;
  int row[7];for(int i=0;i<6;i++)row[i]=S>>i&1;row[6]=1;
  bool piv=false;for(int i=0;i<6;i++){int u=row[i];if(!u)continue;
   if(!bas[i][i]){for(int k=i;k<7;k++)bas[i][k]=row[k]*inv[u]%17;piv=true;break;}
   for(int k=i;k<7;k++)row[k]=(row[k]+289-u*bas[i][k])%17;}
  if(!piv&&row[6]){if(cachehit.size()<1500000)cachehit[need]=-1;return -1;}
  if(single[j].size()<single[ix].size())ix=j;
 }
 for(int k:single[ix])if((A[k]&need)==need){if(cachehit.size()<1500000)cachehit[need]=k;return k;}
 if(cachehit.size()<1500000)cachehit[need]=-1;return -1;
}
// Rank candidates by deficit layers, after exact joint-capacity tests.
const int W=7;int qcap=0;mt19937* prng;
vector<int> search4(array<U,6>d,int r,int cap,int depth){
 if(r==1){int x=fill(d[1]);return x<0?vector<int>{}:vector<int>{x};}
 vector<int> fs=cachedc(d[r]);if(fs.empty())return {};
 array<int,W>need{},mx{};array<U,W>marks{};int nr=0;
 // Every weight below is nonnegative. The random test subsets can only
 // contribute sound necessary rules; this is still a local capped search.
 for(int l=1;l<=r;l++)if(d[l])marks[nr++]=d[l];
 for(int z=0;nr<W&&z<3;z++){U m=0;for(U p=d[1];p;p&=p-1)if((*prng)()%2)m|=p&-p;if(m)marks[nr++]=m;}
 for(int j=0;j<nr;j++)for(int l=1;l<=r;l++)need[j]+=pc(d[l]&marks[j]);
 for(int a:fs)for(int j=0;j<nr;j++)mx[j]=max(mx[j],pc(A[a]&marks[j]));
 for(int j=0;j<nr;j++)if(r*mx[j]<need[j])return {};
 vector<pair<int,int>>order;for(int a:fs){
  int score=0;bool ok=true;for(int j=0;j<nr;j++){int h=pc(A[a]&marks[j]);if(h+(r-1)*mx[j]<need[j]){ok=false;break;}score+=h*(j+1);}
  if(ok)order.emplace_back(score,a);
 }
 if(r>2&&order.size()>(size_t)cap){ // select a mix of high-score and random candidates
  shuffle(order.begin(),order.end(),*prng);int top=cap/2;partial_sort(order.begin(),order.begin()+top,order.end(),[](auto a,auto b){return a.first>b.first;});if((int)order.size()>cap)order.resize(cap);}
 for(auto [score,a]:order){array<U,6>q{};for(int l=1;l<r;l++)q[l]=(d[l]&~A[a])|d[l+1];auto sol=search4(q,r-1,depth?max(10,cap/4):max(12,cap/3),depth+1);if(!sol.empty()){sol.push_back(a);return sol;}}
 return {};
}
vector<int> repair(vector<int>base,array<int,63>cov,int K,int r,int limit,mt19937&rng){array<U,6> ds{};for(int i=0;i<63;i++){int a=max(0,K-cov[i]);if(a>r)return {};for(int j=1;j<=a;j++)ds[j]|=1ull<<i;}
 prng=&rng;return search4(ds,r,limit,0);
}
int main(int ac,char**av){int K=stoi(av[1]),M=stoi(av[2]),size=stoi(av[3]),maxt=stoi(av[4]),cap=stoi(av[5]);mt19937 rng(stoi(av[6]));
 string gfile="six"+to_string(K)+".graphs";vector<int> raw;{ifstream f(gfile);int i,g,e,o,n;while(f>>i>>g>>e>>o>>n){raw.push_back(g);for(int j=0;j<63;j++){int d;f>>d;}}}
 {ifstream f("nonedge.bin",ios::binary);U x;while(f.read((char*)&x,8))A.push_back(x);}int base=A.size();assert(base==223538);for(int a=1;a<128;a++)if(pc(a)<=3)pts.push_back(a);
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){U m=0;for(int k=0;k<63;k++)if(((pts[k]>>i)^(pts[k]>>j))&1)m|=1ull<<k;A.push_back(m);}
 single.resize(63);for(int k=0;k<(int)A.size();k++)for(U m=A[k];m;m&=m-1)single[__builtin_ctzll(m)].push_back(k);
 ifstream in(av[7]);string line;int tot=0;
 while(getline(in,line)){istringstream s(line);string z;int g,d,rr,it;if(!(s>>z>>g)||z!="graph")continue;s>>z>>d>>z>>rr>>z>>it>>z;if(z!="planes"||d!=1)continue;
  vector<int>B;int j;while(s>>j)B.push_back(j);for(int k=0;k<21;k++)if(raw[g]>>k&1)B.push_back(base+k);assert(B.size()==M);array<int,63>all{};
  for(int k:B)for(U m=A[k];m;m&=m-1)all[__builtin_ctzll(m)]++;int def=0;for(int i:all)def+=max(0,K-i);assert(def==1);
  vector<vector<int>>rm;for(int x=0;x<M;x++)for(int y=x+1;y<M;y++){if(size==2){rm.push_back({x,y});continue;}for(int z=y+1;z<M;z++){if(size==3)rm.push_back({x,y,z});else for(int t=z+1;t<M;t++)rm.push_back({x,y,z,t});}}
  shuffle(rm.begin(),rm.end(),rng);if((int)rm.size()>maxt)rm.resize(maxt);
  for(auto&R:rm){auto cv=all;for(int t:R)for(U m=A[B[t]];m;m&=m-1)cv[__builtin_ctzll(m)]--;
   auto found=repair(B,cv,K,size,cap,rng);if(found.empty())continue;vector<int>out;for(int i=0;i<M;i++)if(find(R.begin(),R.end(),i)==R.end())out.push_back(B[i]);out.insert(out.end(),found.begin(),found.end());
   array<int,63>cc{};for(int k:out)for(U m=A[k];m;m&=m-1)cc[__builtin_ctzll(m)]++;assert(out.size()==M&&*min_element(cc.begin(),cc.end())>=K);
   cout<<"EXACT WITNESS";for(int t:out)cout<<" "<<t;cout<<endl;return 0;
  }
  cout<<"seed "<<tot++<<" graph "<<g<<" replacement "<<size<<" tested "<<rm.size()<<" cache "<<cachehit.size()<<endl;
 }
}
