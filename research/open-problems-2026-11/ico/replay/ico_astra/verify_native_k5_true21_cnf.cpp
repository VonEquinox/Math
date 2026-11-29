// Independent Boolean encoding. No MRV/matching, ray closure, propagation
// or state transitions from the direct native circuit DFS are used.
// en=candidate extreme generators of a single actual profile; selectors
// describe a union of generator supports (every nonnegative combination
// has this property). Every allowed actual NMF gives a satisfying model.
#include "cadical.hpp"
#include <array>
#include <algorithm>
#include <cassert>
#include <fstream>
#include <iostream>
#include <vector>
#include <memory>
using namespace std;using M=unsigned;int H[2],F[10],ax[24];M rmax[24],rmin0[24];
vector<M>shape[1024],K;vector<vector<M>>diags;int nv,cc;M FULL=(1u<<30)-1;int lim=0;using T=CaDiCaL::Solver;T*s;ostream*fcn=nullptr;
int newv(){return ++nv;}void clause(vector<int>c){cc++;for(int v:c){s->add(v);if(fcn)*fcn<<v<<" ";}s->add(0);if(fcn)*fcn<<"0\n";}
void cone(vector<int>bit,const vector<M>&r,int delta){vector<int>y(r.size());for(int&z:y)z=newv();
 for(int i=0;i<(int)r.size();i++){M z=r[i];while(z){int c=__builtin_ctz(z);z&=z-1;clause({-y[i],bit[c]});}}
 for(int j=0;j<30;j++){vector<int>cc={-bit[j]};for(int i=0;i<int(r.size());i++)if((r[i]>>j)&1)cc.push_back(y[i]);clause(cc);}
 clause(y);
 if(delta>=0)for(M d=delta;d;d&=d-1){const auto&t=shape[delta^(d&-d)];vector<int>a;for(int i=0;i<int(r.size());i++)if(find(t.begin(),t.end(),r[i])==t.end())a.push_back(y[i]);clause(a);}
}
int main(int ac,char**av){assert(ac>=8);int sh=atoi(av[3]),mod=atoi(av[4]),mn=atoi(av[5]),mx=atoi(av[6]),cf=atoi(av[7]);ifstream I(av[1]),J(av[2]);fill(ax,ax+24,-1);for(int&i:H)I>>i;for(int i=0;i<10;i++){I>>F[i];ax[F[i]]=i;}for(M&z:rmax)I>>z;for(M&z:rmin0)I>>z;int n,N;I>>n;K.resize(n);for(M&z:K)I>>z;I>>N;for(int j=0;j<N;j++){int k;I>>k>>n;shape[k].resize(n);for(M&z:shape[k])I>>z;}I>>N;diags.resize(N);for(auto&z:diags){I>>n;z.resize(n);for(M&a:z)I>>a;}
 int id,di,mask,join,anchor[10],types[9];while(J>>id>>di>>mask>>join){for(int&x:anchor)J>>x;for(int&x:types)J>>x;if(id%mod!=sh||id<mn||id>mx)continue;unique_ptr<T>u(new T);s=u.get();s->set("quiet",1);if(cf)s->limit("conflicts",cf);int check=ac>=9?atoi(av[8]):0;s->set("check",check);s->set("checkproof",check?3:0);nv=cc=0;const auto&C=diags[di];int k=C.size();vector<vector<int>>act(9,vector<int>(30)),W(k,vector<int>(30));for(auto&z:act)for(int&a:z)a=newv();for(auto&z:W)for(int&a:z)a=newv();
 M ub[9],ku[26];fill(ub,ub+9,FULL);fill(ku,ku+26,FULL);for(int f=0;f<10;f++)if(anchor[f]>=0){M a=rmax[F[f]];ku[anchor[f]]&=a;for(int i=0;i<9;i++)if(C[anchor[f]]>>i&1)ub[i]&=a;}
 for(int i=0;i<9;i++){vector<M>rr;for(M b:shape[types[i]])if(!(b&~ub[i]))rr.push_back(b);cone(act[i],rr,types[i]);}
 for(int i=0;i<k;i++){for(int j=0;j<30;j++){vector<int>rr={-W[i][j]};for(int n=0;n<9;n++)if(C[i]>>n&1){rr.push_back(act[n][j]);clause({-act[n][j],W[i][j]});}clause(rr);}vector<M>rr;M w=0;for(int n=0;n<9;n++)if(C[i]>>n&1)w|=ub[n];w&=ku[i];for(M v:K)if(!(v&~w))rr.push_back(v);cone(W[i],rr,-1);}
 vector<vector<int>>byc(k);for(int i=23;i>=0;i--){if(i==H[0]||i==H[1]||(join&&i==15))continue;vector<int>d;M want=rmin0[i],perm=rmax[i];if(join&&i==13)perm&=rmax[15];
 for(int b=k-1;b>=0;b--){int fi=ax[i];if(fi>=0&&anchor[fi]>=0&&anchor[fi]!=b)continue;int v=newv();d.push_back(v);byc[b].push_back(v);
 for(int j=0;j<30;j++){if(want>>j&1)clause({-v,W[b][j]});if(!(perm>>j&1))clause({-v,-W[b][j]});}}
 clause(d);}
 for(auto&x:byc){for(int i=0;i<int(x.size());i++)for(int j=0;j<i;j++)clause({-x[i],-x[j]});}
 int ans=s->solve();cout<<id<<" diagram "<<di<<" E "<<mask<<" axial-shared "<<join<<" vars "<<nv<<" clauses "<<cc<<" answer "<<ans<<" "<<(ans==20?"UNSAT":ans==10?"SAT":"OPEN")<<endl;
 }}
