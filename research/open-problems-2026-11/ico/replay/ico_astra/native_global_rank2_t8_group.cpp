#include <iostream>
#include <fstream>
#include <array>
#include <algorithm>
#include <cassert>
#include <vector>
#include <set>
#include <map>
using namespace std;using B=unsigned;using A=array<B,4>;int pc(B x){return __builtin_popcount(x);}
A comb(A a,A b){for(int i=0;i<4;i++)a[i]|=b[i];return a;}
B whole(const A&a){return a[0]&a[1]&a[2]&a[3];}
vector<B> maximal(set<B>&s){vector<B>r(s.begin(),s.end()),z;sort(r.begin(),r.end(),[](B a,B b){return pc(a)>pc(b);});for(B m:r){bool ok=true;for(B v:z)if(!(m&~v)){ok=false;break;}if(ok)z.push_back(m);}return z;}
int main(int ac,char**av){ifstream f(av[1]);ofstream o(av[2]);B S[30],R[92];A U[92]{};for(B&s:S)f>>s;for(int k=0;k<92;k++){f>>R[k];for(int j=0;j<30;j++){if((R[k]&S[j])!=R[k])continue;B y=S[j];for(int h=0;h<4;h++){B b=y&-y;y-=b;if(R[k]&b)U[k][h]|=1u<<j;}}}
 int n,a,b,c,orb;f>>n;map<int,int>hist,exact;long long trip[4]{};set<B>target;
 for(int it=0;it<n;it++){f>>a>>b>>c>>orb;A w=comb(comb(U[a],U[b]),U[c]);B B0=whole(w);set<B>t1,t2;for(int p=0;p<92;p++){A s=comb(w,U[p]);t1.insert(whole(s));for(int q=0;q<p;q++)t2.insert(whole(comb(s,U[q])));}
 auto g1=maximal(t1),g2=maximal(t2);int M=0;set<B>T;
 for(int i=0;i<int(g2.size());i++){B u=g2[i];for(int j=0;j<=i;j++){B v=u|g2[j];int nb=pc(v);if(nb+pc(g1[0]&~B0)<11)continue;for(B z:g1){if(nb+pc(z&~B0)<11)break;B q=v|z;int w0=pc(q);M=max(M,w0);if(w0>=11)T.insert(q);}}}
 if(M>=11){for(B m:T){target.insert(m);o<<it<<" "<<a<<" "<<b<<" "<<c<<" "<<m<<endl;}hist[M]+=orb;exact[M]++;}
 }
 cout<<"retained triple model raw physical counts bound / number of starting sources";for(auto [m,k]:hist)cout<<" "<<m<<":"<<k<<" (reps "<<exact[m]<<")";cout<<" retained physical representative target masks "<<target.size()<<endl;}
