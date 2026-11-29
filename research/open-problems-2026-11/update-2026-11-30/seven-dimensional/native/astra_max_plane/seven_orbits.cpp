// n=7 via the exact maximum determinant D_6=9 certified independently by basis_crosscheck.cpp (no external database).
// In a Cramer numerator column of 1's, subtract a chosen row from all others.
// In the remaining 6 columns each difference column is globally 0/1 or 0/-1, so abs(numerator)<=D_6.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
using namespace std;using u128=__uint128_t;using ll=long long;
ofstream types;int a[7],sums[128],cw[128],fac[8],masksz[33];u128 masks[33];
map<int,ll> hist;map<int,int> orbit_hist;ll number=0;int orbs=0,top_frac=0;
int ctz(u128 v){return uint64_t(v)?__builtin_ctzll(uint64_t(v)):64+__builtin_ctzll(uint64_t(v>>64));}
bool fullrank(u128 h){int row[7][7]{};int used=0;while(h){int x=ctz(h);h&=h-1;int v[7];for(int i=0;i<7;++i)v[i]=(x>>i)&1;for(int i=0;i<7;++i)if(v[i]){if(!(used>>i&1)){used|=1<<i;copy(v,v+7,row[i]);if(used==127)return true;break;}int t=v[i],s=row[i][i];for(int j=i+1;j<7;++j)v[j]=((s*v[j]-t*row[i][j])%127+127)%127;v[i]=0;}}return false;}
void solve(){int g=0;for(int v:a)g=gcd(g,v);if(!g)return;
 fill(masks,masks+33,0);fill(masksz,masksz+33,0);
 for(int x=1;x<128;++x){int s=sums[x^(x&-x)]+a[__builtin_ctz(x)];sums[x]=s;if(s>=1&&s<=32){masks[s]|=u128(1)<<x;++masksz[s];}}
 for(int b=1;b<=32;++b){if(masksz[b]<7||gcd(g,b)>1||!fullrank(masks[b]))continue;
  int orbit=5040;for(int i=0,j=0;i<7;i=j){j=i+1;while(j<7&&a[i]==a[j])++j;orbit/=fac[j-i];}
  int w=0;for(u128 h=masks[b];h;h&=h-1)w+=cw[ctz(h)];
  if(types.is_open()){types<<b;for(int t:a)types<<" "<<t;types<<" "<<orbit<<" "<<w<<"\n";}
  ++orbs;number+=orbit;hist[w]+=orbit;orbit_hist[w]++;if(b>1)top_frac=max(top_frac,w);
  assert(w==5040||6*(5040-w)>=5040);}
}
void gen(int k,int a0){if(k==7){solve();return;}for(a[k]=a0;a[k]<=9;++a[k])gen(k+1,a[k]);}
int main(int ac,char**av){if(ac>2)return 2;if(ac==2)types.open(av[1]);fac[0]=1;for(int i=1;i<=7;i++)fac[i]=fac[i-1]*i;for(int x=1;x<128;x++){int k=__builtin_popcount(x);cw[x]=fac[k-1]*fac[7-k];}gen(0,-9);
 cerr<<"labeled="<<number<<" hyperplane_orbits="<<orbs<<" top_fractional_units="<<top_frac<<" of 5040\n";
 cout<<"weight_units,labeled,orbits\n";
 for(auto z=hist.rbegin();z!=hist.rend();++z)cout<<z->first<<","<<z->second<<","<<orbit_hist[z->first]<<'\n';
}
