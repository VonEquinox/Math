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
vector<int> repair(vector<int>base,array<int,63>cov,int K,int r,int limit,mt19937&rng){
 U one=0,two=0,three=0;int m=0;for(int i=0;i<63;i++){int c=max(0,K-cov[i]);m+=c;if(c>r)return {};if(c>=1)one|=1ull<<i;if(c>=2)two|=1ull<<i;if(c>=3)three|=1ull<<i;}
 if(r==2){auto J=cachedc(two);for(int i:J){int k=fill((one&~A[i])|two);if(k>=0)return {i,k};}return {};}
 auto J=cachedc(three);if((int)J.size()>limit){shuffle(J.begin(),J.end(),rng);J.resize(limit);} 
 for(int t:J){U n2=(two&~A[t])|three,n1=(one&~A[t])|two;auto B=cachedc(n2);
  if((int)B.size()>6*limit){shuffle(B.begin(),B.end(),rng);B.resize(6*limit);}
  for(int j:B){int f=fill((n1&~A[j])|n2);if(f>=0)return {t,j,f};}
 }return {};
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
  vector<vector<int>>rm;for(int x=0;x<M;x++)for(int y=x+1;y<M;y++){if(size==2){rm.push_back({x,y});continue;}for(int z=y+1;z<M;z++)rm.push_back({x,y,z});}
  shuffle(rm.begin(),rm.end(),rng);if((int)rm.size()>maxt)rm.resize(maxt);
  for(auto&R:rm){auto cv=all;for(int t:R)for(U m=A[B[t]];m;m&=m-1)cv[__builtin_ctzll(m)]--;
   auto found=repair(B,cv,K,size,cap,rng);if(found.empty())continue;vector<int>out;for(int i=0;i<M;i++)if(find(R.begin(),R.end(),i)==R.end())out.push_back(B[i]);out.insert(out.end(),found.begin(),found.end());
   array<int,63>cc{};for(int k:out)for(U m=A[k];m;m&=m-1)cc[__builtin_ctzll(m)]++;assert(out.size()==M&&*min_element(cc.begin(),cc.end())>=K);
   cout<<"EXACT WITNESS";for(int t:out)cout<<" "<<t;cout<<endl;return 0;
  }
  cout<<"seed "<<tot++<<" graph "<<g<<" replacement "<<size<<" tested "<<rm.size()<<" cache "<<cachehit.size()<<endl;
 }
}
