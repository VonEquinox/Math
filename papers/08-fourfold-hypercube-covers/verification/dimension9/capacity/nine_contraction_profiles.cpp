#include <cassert>
// Compute complete weighted layer counts on a general contraction of ten augmented labels.
// Reads n8_signed_orbits.tsv (428449 S9 orbits). Every mask of permuted color inspected.
#include <bits/stdc++.h>
using namespace std; using U=uint64_t;using V=array<int,4>;
U pos[256][4];int pc[256],lay[256],ts[256],low[256],pred[256];
int main(){ios::sync_with_stdio(false);cin.tie(nullptr);
 for(int x=0;x<256;x++){pc[x]=__builtin_popcount((unsigned)x);lay[x]=min(pc[x],9-pc[x])-1;ts[x]=pc[x]+(pc[x]&1);if(x){low[x]=__builtin_ctz((unsigned)x);pred[x]=x&(x-1);}for(int v=1;v<256;v++)if(__builtin_parity((unsigned)(v&x)))pos[v][x>>6]|=U(1)<<(x&63);}
 unordered_set<uint32_t> hists[2][9];long long nn=0;int d,a[9],hh[4],S[256]={};
 while(cin>>d){for(int&v:a)cin>>v;for(int&v:hh)cin>>v;assert(accumulate(a,a+9,0)==2*d);nn++;
 U H[4][4]={};int sz[4]={};
 for(int x=1;x<256;x++){S[x]=S[pred[x]]+a[low[x]];if(S[x]==d){H[lay[x]][x>>6]|=U(1)<<(x&63);sz[lay[x]]++;}}
 assert(equal(sz,sz+4,hh));
 for(int v=1;v<256;v++){uint32_t p=0,q=0;for(int l=0;l<4;l++){int z=0;for(int j=0;j<4;j++)z+=__builtin_popcountll(H[l][j]&pos[v][j]);p=(p<<8)|z;q=(q<<8)|(sz[l]-z);}hists[1][ts[v]].insert(p);hists[0][ts[v]].insert(q);}
 }
 cerr<<"n8 orbit count "<<nn<<"\n";assert(nn==428449);
 for(int g=0;g<2;g++)for(int t=2;t<=8;t+=2){vector<V> vv,pv;for(auto w:hists[g][t])vv.push_back({int(w>>24),int(w>>16&255),int(w>>8&255),int(w&255)});sort(vv.begin(),vv.end(),[](V x,V y){return accumulate(x.begin(),x.end(),0)>accumulate(y.begin(),y.end(),0);});for(V v:vv){bool bad=false;for(V z:pv)if(z[0]>=v[0]&&z[1]>=v[1]&&z[2]>=v[2]&&z[3]>=v[3]){bad=true;break;}if(!bad)pv.push_back(v);}sort(pv.begin(),pv.end());for(V z:pv){cout<<g<<" "<<t;for(auto a:z)cout<<" "<<a;cout<<"\n";}cerr<<g<<" "<<t<<" "<<vv.size()<<" -> "<<pv.size()<<"\n";}}
