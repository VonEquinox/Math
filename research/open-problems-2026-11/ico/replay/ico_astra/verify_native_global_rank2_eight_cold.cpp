// Independent all 37,820 base support triples, NO group symmetry reduction.
// Encode deficits of each native four-set by the 15 possible four-bit masks,
// aggregated across all 30 native columns in four transversal bit planes.
// For each axis a second transport-source broadens it; union true failure
// columns of different rank-two axes ONLY after completing their own four-sets.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <unordered_set>
#include <vector>
using namespace std;using B=uint32_t;using Q=uint64_t;using A=array<B,4>;int pc(B v){return __builtin_popcount(v);}A uni(A a,A b){return {a[0]|b[0],a[1]|b[1],a[2]|b[2],a[3]|b[3]};}B hit(A a){return a[0]&a[1]&a[2]&a[3];}
int main(int ac,char**av){ifstream f(av[1]);int S[30],n;f>>n;assert(n==62);for(int&s:S)f>>s;vector<A>w;for(int i=0;i<92;i++){int a;B src;if(i<62){f>>a>>src;}else a=S[i-62];A u{};for(int j=0;j<30;j++)if((S[j]&a)==a){int id=3;for(int b=S[j];b;b&=b-1)if(a&(b&-b))u[id--]|=1u<<j;else id--;}w.push_back(u);}
 vector<A>p;for(int q=0;q<92;q++)for(int g=q+1;g<92;g++)p.push_back(uni(w[q],w[g]));int seen=0,first=0,complex=0,best0=0;Q loops=0;
 int m=atoi(av[2]);
 for(int a=0;a<62;a++)for(int b=0;b<a;b++)for(int c=0;c<b;c++){seen++;A u=uni(uni(w[a],w[b]),w[c]);B old=hit(u);int base=pc(old);vector<B>x,y;int l=0,r=0;for(auto &v:w){B h=hit(uni(v,u))&~old;x.push_back(h);l=max(l,pc(h));}for(auto&v:p){B h=hit(uni(v,u))&~old;y.push_back(h);r=max(r,pc(h));}if(base+l+2*r<m){first++;continue;}
 sort(x.begin(),x.end());x.erase(unique(x.begin(),x.end()),x.end());sort(y.begin(),y.end());y.erase(unique(y.begin(),y.end()),y.end());sort(x.begin(),x.end(),[](B a,B b){return pc(a)>pc(b);});sort(y.begin(),y.end(),[](B a,B b){return pc(a)>pc(b);});complex++;
 for(int i=0;i<int(y.size());i++){int pi=pc(y[i]);if(base+pi+r+l<m)break;for(int j=0;j<=i;j++){int pj=pc(y[j]);if(base+pi+pj+l<m)break;B pair=y[i]|y[j];int k0=pc(pair);if(base+k0+l<m)continue;for(B v:x){if(base+k0+pc(v)<m)break;loops++;int n=base+pc(pair|v);best0=max(best0,n);if(n>=m){cout<<"FOUND at least "<<n<<" base "<<a<<" "<<b<<" "<<c<<endl;return 2;}}}}
 }
 cout<<"PASS exhaustive all "<<seen<<" native three-source bases, direct per-axis gain upper "<<first<<", full union comparisons needed "<<complex<<", final threshold trials "<<loops<<", no "<<m<<" complete native vertices"<<endl;}
