#include <algorithm>
#include <numeric>
#include <vector>
#include <iostream>
using namespace std;
int P,Q;vector<int>R,C,d,e;
int bc(int x){return __builtin_popcount(x);}
struct UF{int p[200],v[200]={};UF(){iota(p,p+200,0);}pair<int,int>root(int x){int b=0;while(x!=p[x]){b^=v[x];x=p[x];}return{x,b};}bool unequal(int x,int y){auto[a,b]=root(x);auto[c,z]=root(y);if(a==c)return (b^z)==1;p[c]=a;v[c]=1^b^z;return true;}};
#include "rect_cone_minor43.hpp"
int main(){while(cin>>P>>Q){vector<int> pos(P),all(P);R.assign(P,0);C.assign(Q,0);d.assign(P,0);e.assign(Q,0);for(int i=0;i<P;i++)cin>>all[i];for(int i=0;i<P;i++)cin>>pos[i];for(int i=0;i<P;i++){d[i]=bc(all[i]);for(int j=0;j<Q;j++)if(all[i]>>j&1)e[j]++;}int ans=0;UF u;u.unequal(P*Q,P*Q+1);for(int h=1;h<=P;h++){R[h-1]=all[h-1];for(int j=0;j<Q;j++)if((R[h-1]>>j)&1){C[j]|=1<<(h-1);u.unequal((h-1)*Q+j,((pos[h-1]>>j)&1)?P*Q:P*Q+1);}UF f=u;if(!rectcone43::check(h,f))ans|=1<<h;}cout<<ans<<'\n';}}
