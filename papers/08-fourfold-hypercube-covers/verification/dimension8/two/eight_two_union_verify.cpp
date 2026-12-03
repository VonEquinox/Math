// Independent b=2 check: synthesize BOTH possible physical odd supports and glue them.
// No legacy tetrahedron tables, no carry-signature reductions, no input Gaussian projections.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <numeric>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;using U=uint64_t;using A=vector<int>;
int lam[13],nh[13],H[13][40],rr[2],eb[2][7],bb[2][7],sel[8],rep[256],sp[256];
U ch[13][256],masks[13],lo[13][256],hi[13][256];unordered_set<U>lin[13];
long long pairsSeen=0,complete=0,areaPass=0;int ar[13];
bool par(int x){return __builtin_parity((unsigned)x);}
bool independent(const A&v){int B[8]{};for(int z:v){int x=z;while(x){int p=__builtin_ctz(x);if(!B[p]){B[p]=x;break;}x^=B[p];}if(!x)return false;}return true;}
vector<A> active_sets(int k){int L=lam[11+k],s=rr[k]+2;vector<A>out;A forms,dual(256,-1);
 for(int x=1;x<256;x++){if(x>=(x^L))continue;int v=0;for(int i=0;i<7;i++)if(par(x&eb[k][i]))v|=1<<i;
  for(int z=0;z<128;z++){int a=0,y=0;for(int i=0;i<7;i++)if(z>>i&1){a^=bb[k][i];y^=eb[k][i];}if(a==v){dual[x]=y;forms.push_back(x);break;}}}
 int cliqueN=0;A q;
 function<void(A)>rec=[&](A can){if((int)q.size()==s-1){cliqueN++;for(int t=0;t<(1<<(s-1));t++){A v=q;int xx=0;for(int j=0;j<s-1;j++){if(t>>j&1)v[j]^=L;xx^=v[j];}if(xx==L){sort(v.begin(),v.end());assert(independent(v));out.push_back(v);}}return;}
  for(int i=0;i<(int)can.size();i++){if(q.size()+can.size()-i<s-1)break;A n;for(int j=i+1;j<(int)can.size();j++)if(par(dual[can[i]]&can[j]))n.push_back(can[j]);q.push_back(can[i]);rec(n);q.pop_back();}};
 rec(forms);assert(cliqueN==(s==8?288:6));sort(out.begin(),out.end());assert(adjacent_find(out.begin(),out.end())==out.end());return out;}
int pmask(int r,int m,int k,int a){int sz=__builtin_popcount((unsigned)m)+1;int eff=sz+(sz&1);if(eff==2)return 0;if(eff==6)return 80;if(eff==8)return 70;assert(eff==4);int q[4],c=0;if(sz&1)q[c++]=0;for(int j=0;j<k;j++)if(m>>j&1)q[c++]=sel[j];q[c++]=a;assert(c==4);
 for(int t=0;t<(r<11?16:1);t++){U once=0,twice=0;for(int i=0;i<4;i++){U h=ch[r][q[i]]^((t>>i&1)?masks[r]:0);twice^=once&h;once^=h;}if(!once&&twice==masks[r])return 96;}return 64;}
bool addpt(int k,int a){if(rep[a]>=0)return false;for(int r=0;r<13;r++){int u=rep[lam[r]^a];if(u<0)continue;U next=hi[r][u]^(lo[r][u]&ch[r][a]);if(r>=11)next^=masks[r];if(!lin[r].count(next))return false;
 if(!(ar[r]=pmask(r,u,k,a)))return false;}int n=1<<k;sel[k]=a;for(int v=0;v<n;v++){sp[n+v]=sp[v]^a;rep[sp[n+v]]=n+v;}if(k<7)for(int r=0;r<13;r++)for(int v=0;v<n;v++){hi[r][n+v]=hi[r][v]^(lo[r][v]&ch[r][a]);lo[r][n+v]=lo[r][v]^ch[r][a];}return true;}
void poppt(int k){for(int i=1<<k;i<2<<k;i++)rep[sp[i]]=-1;}
void fillrest(int k,int start){if(k==8){complete++;if(accumulate(ar,ar+13,0)>=1020){areaPass++;for(int i:sel)cout<<i<<' ';cout<<'\n';}return;}
 for(int x=start;x<256;x++)if(addpt(k,x)){fillrest(k+1,x+1);poppt(k);}}
void rootSet(const A&v){pairsSeen++;int k=0;for(int x:v){if(!addpt(k,x))break;k++;}if(k==(int)v.size())fillrest(k,1);for(int i=k;i-->0;)poppt(i);}
U key(const A&v,int subset){U w=0;for(int j=0;j<(int)v.size();j++)if(subset>>j&1)w=w*256+v[j];return w;}
int main(int argc,char**argv){if(argc!=3){cerr<<"usage: "<<argv[0]<<" INDEPENDENT_MODELS MODEL_INDEX\n";return 2;}ifstream f(argv[1]);int M;char* end=nullptr;long index=strtol(argv[2],&end,10);if(!(f>>M)||M!=120||end==argv[2]||*end||index<0||index>=M)return 2;int req=static_cast<int>(index);for(int m=0;m<=req;m++){for(int&r:lam)f>>r;for(int i=0;i<13;i++){f>>nh[i];assert(nh[i]>0&&nh[i]<=40);for(int j=0;j<nh[i];j++)f>>H[i][j];}f>>rr[0]>>rr[1];for(int i=0;i<2;i++){for(int&x:eb[i])f>>x;for(int&x:bb[i])f>>x;}}for(int r=0;r<13;r++){masks[r]=(U(1)<<nh[r])-1;for(int x=0;x<256;x++){U v=0;for(int j=0;j<nh[r];j++)if(par(x&H[r][j]))v|=U(1)<<j;ch[r][x]=v;lin[r].insert(v);}}
 fill(rep,rep+256,-1);rep[0]=0;sp[0]=0;auto AA=active_sets(0);if(lam[11]==lam[12]){for(auto&v:AA)rootSet(v);}else{auto CC=active_sets(1);int len=AA[0].size()+CC[0].size()-8;assert(len>=2);
 unordered_multimap<U,int> bucket;for(int i=0;i<(int)AA.size();i++)for(int m=1;m<1<<(int)AA[i].size();m++)if(__builtin_popcount((unsigned)m)==len)bucket.emplace(key(AA[i],m),i);
 for(auto&c:CC){for(int m=1;m<1<<(int)c.size();m++)if(__builtin_popcount((unsigned)m)==len){U k=key(c,m);auto lr=bucket.equal_range(k);for(auto p=lr.first;p!=lr.second;p++){auto&a=AA[p->second];A inter;set_intersection(a.begin(),a.end(),c.begin(),c.end(),back_inserter(inter));U first=0;for(int j=0;j<len;j++)first=first*256+inter[j];if(first!=k)continue;A u;set_union(a.begin(),a.end(),c.begin(),c.end(),back_inserter(u));if(independent(u))rootSet(u);}}}}
 cerr<<req<<" glued "<<pairsSeen<<" complete "<<complete<<" area "<<areaPass<<'\n';}
