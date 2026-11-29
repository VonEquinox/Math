// Independent finite audit: enumerate ordered binary bases up to coordinate permutation,
// not bounded normal vectors. Rational normals from exact signed maximal minors.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <fstream>
#include <map>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
int n,max_abs_det=0,F[8],minorv[7][128];long long num_basis=0;vector<int> subsets[8];set<array<int,7>> normals;
void add_row(const int depth,const int min_weight,const array<int,6>& colprefix){
 const int next=depth+1;
 for(int x=1;x<(1<<n);++x){
  int wt=__builtin_popcount(x);if(wt<min_weight)continue;
  // Identical prefixes form a contiguous block; in that block sort the new bits 0<=1.
  bool canonical=true;for(int j=1;j<n;++j)if(colprefix[j-1]==colprefix[j]&&((x>>(j-1))&1)>((x>>j)&1))canonical=false;
  if(!canonical)continue;
  int extended=x|(1<<n);bool independent=false;
  for(int sm:subsets[next]){
   int val=0,sgn=(next%2?1:-1);
   for(int s=sm;s;s&=s-1){int b=s&-s;if(extended&b)val+=sgn*minorv[depth][sm^b];sgn=-sgn;}
   minorv[next][sm]=val;if(!(sm&(1<<n))&&val)independent=true;
  }
  // If the first d original (not augmented) rows are dependent they cannot extend to a basis.
  if(!independent)continue;
  if(next<n){array<int,6> cp{};for(int j=0;j<n;++j)cp[j]=2*colprefix[j]+((x>>j)&1);add_row(next,wt,cp);}
  else{
   ++num_basis;max_abs_det=max(max_abs_det,abs(minorv[n][(1<<n)-1]));array<int,7> key{};int g=0;
   for(int j=0;j<=n;++j){key[j]=(j%2?-1:1)*minorv[n][((1<<(n+1))-1)^(1<<j)];g=gcd(g,key[j]);}
   key[n]=-key[n];if(key[n]<0)g=-g;
   for(int j=0;j<=n;++j)key[j]/=g;
   assert(key[n]>0);for(int i=1;i<n;++i)for(int j=i;j>0&&key[j]<key[j-1];--j)swap(key[j],key[j-1]);normals.insert(key);
  }
 }
}
int main(int argc,char**argv){
 if(argc!=2&&argc!=3)return 1;
 n=stoi(argv[1]);if(n<2||n>6)return 1;
 ofstream out;if(argc==3)out.open(argv[2]);
 F[0]=1;for(int i=1;i<=7;++i)F[i]=F[i-1]*i;
 for(int z=0;z<(1<<(n+1));++z)subsets[__builtin_popcount(z)].push_back(z);
 minorv[0][0]=1;array<int,6> none{};add_row(0,1,none);
 map<int,long long> hist;long long total=0;for(auto a:normals){
  if(out.is_open()){out<<a[n];for(int j=0;j<n;++j)out<<" "<<a[j];out<<"\n";}
  int orbit=F[n];for(int j=0,i=0;i<n;i=j){for(j=i+1;j<n&&a[i]==a[j];++j){}orbit/=F[j-i];}
  int w=0;for(int x=1;x<(1<<n);++x){int val=0;for(int j=0;j<n;++j)if(x&(1<<j))val+=a[j];if(val==a[n]){int s=__builtin_popcount(x);w+=F[s-1]*F[n-s];}}
  hist[w]+=orbit;total+=orbit;
 }
 cout<<"n="<<n<<" max_det="<<max_abs_det<<" weight-sorted basis-orbits="<<num_basis<<" hyperplane orbits="<<normals.size()<<" labeled="<<total<<" unit="<<hist[F[n]]<<" target="<<hist[F[n]-F[n]/(n-1)]<<"\n  histogram:";for(auto [v,k]:hist)if(k)cout<<' '<<v<<':'<<k;cout<<'\n';
}
