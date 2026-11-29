// Standalone exhaustive necessary-condition certificate: rank-three quotient, six distinct
// projective points, no three collinear. Uses only oriented-matroid basis signs, not any metric.
#include <array>
#include <cassert>
#include <algorithm>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using a3=array<int,3>;using a4=array<int,4>;using a6=array<int,6>;
int chi[6][6][6],q[12],z,ords=0; vector<pair<int,int>>pairs;vector<a4>quad;vector<pair<int,int>> circ;long long assignments=0,kept=0;map<int,long long> byN;
void sign_triple(int a,int b,int c,int t){chi[a][b][c]=chi[b][c][a]=chi[c][a][b]=t;chi[a][c][b]=chi[c][b][a]=chi[b][a][c]=-t;}
void check(){int d=z;for(int i=0;i<12;i+=2)d+=q[i]*q[i+1];if(d<6)return;assignments++;
 vector<int>m;int head=0,shift[12];for(int i=0;i<z;i++)m.push_back(1<<head++);for(int i=0;i<12;i++){shift[i]=head;head+=q[i];}assert(head==11);
 auto add=[&](int s){auto rec=[&](auto&&self,int p,int b)->void{if(!p){m.push_back(b);return;}int j=__builtin_ctz(p);for(int a=0;a<q[j];a++)self(self,p&(p-1),b|(1<<(shift[j]+a)));};rec(rec,s,0);};
 for(auto p:circ){add(p.first);if(p.second)add(p.second);}
 if(m.size()<30)return;
 // A width-11 realization uses all slots. Every pair of them is used on >=4 distinct target
 // vertices by the independent delete-any-three previous-minor bound (SPARSE_GALE.md).
 int used=0;for(int s:m)used|=s;if(used!=2047)return;
 for(int i=0;i<11;i++)for(int j=0;j<i;j++){int t=0;for(int s:m)t+=!!(s&((1<<i)|(1<<j)));if(t<4)return;}
 kept++;byN[m.size()]++;assert(z==0&&d==6);int groups=0;
 for(int i=0;i<12;i+=2)if(q[i]*q[i+1]){groups++;int l=min(q[i],q[i+1]),h=max(q[i],q[i+1]);assert(l==2&&h==3);}
 assert(groups==1); // every remaining short circuit is one of precisely the six pairs on this line.
}
void allocate(int l,int rem){if(l==6){if(rem==0)check();return;}for(int n=1;n<=rem-(5-l);n++)for(int p=0;p<=n;p++){q[2*l]=p;q[2*l+1]=n-p;allocate(l+1,rem-n);}}
int main(){
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){if(j<5)pairs.push_back({i,j});for(int k=j+1;k<6;k++){if(k<5)sign_triple(i,j,k,1);for(int h=k+1;h<6;h++)quad.push_back({i,j,k,h});}}
 assert(pairs.size()==10&&quad.size()==15);
 for(int s=0;s<512;s++){ // first flag fixed + by reorienting the sixth vector
  for(int h=0;h<10;h++)sign_triple(pairs[h].first,pairs[h].second,5,(s<<1)>>h&1?-1:1);
  bool good=true;for(int f=0;f<6;f++)for(auto u:quad){if(find(u.begin(),u.end(),f)!=u.end())continue;int a=u[0],b=u[1],c=u[2],d=u[3];int A=chi[f][a][b]*chi[f][c][d],B=-chi[f][a][c]*chi[f][b][d],C=chi[f][a][d]*chi[f][b][c];if(A==B&&B==C)good=false;}
  if(!good)continue;ords++;circ.clear();for(int i=0;i<6;i++)circ.push_back({3<<(2*i),0});for(auto u:quad){
   int pos=0,neg=0;for(int i=0;i<4;i++){a3 h;int n=0;for(int j=0;j<4;j++)if(i!=j)h[n++]=u[j];int a=(i%2?-1:1)*chi[h[0]][h[1]][h[2]];int t=2*u[i]+int(a<0);pos|=1<<t;neg|=1<<(t^1);}circ.push_back({pos,neg});
  }
  for(z=0;z<2;z++)allocate(0,11-z);
 }
 assert(kept>0);cout<<"PASS all "<<ords<<" Grassmann-Pluecker-consistent uniform oriented extensions of a conic-ordered five-point projective frame (all crossing ratios); "<<assignments<<" labelled signed decorations with >=6 short circuits before mandatory counts, "<<kept<<" with N>=30, all labels used and pair survival; raw N: ";for(auto [n,t]:byN)cout<<n<<":"<<t<<" ";cout<<". All exactly six short circuits, a unique 2x3 opposite line. With the archived exact 91-grid proof such a uniform six-direction realization is impossible.\n";
}
