#include <bits/stdc++.h>
using namespace std;using U=uint64_t;struct B{U l,h;int card()const{return __builtin_popcountll(l)+__builtin_popcountll(h);}bool operator==(B x)const{return l==x.l&&h==x.h;}};B operator|(B x,B y){return{x.l|y.l,x.h|y.h};} B operator&(B x,B y){return{x.l&y.l,x.h&y.h};}B operator-(B x,B y){return{x.l&~y.l,x.h&~y.h};}
struct H{B b;int d,a[8];};vector<H>A;int k,m,L;vector<int>fixc,old,removed,stackx,gsol;vector<int>hit[128];vector<char>cut;map<vector<int>,int>ID;long long nodes=0,sub=0;int lim=300000;vector<int>fc;
bool eqcover(const vector<int>&C){for(int p=1;p<128;p++){int z=0;for(int i:C)if(((p<64?A[i].b.l:A[i].b.h)>>(p%64))&1)z++;if(z<k)return false;}return true;}
// If the final required native points are consistent, recover an exact rational plane.
bool last_plane(B B0,H&ans){
 int E[7][8]{},rank=0,pm=0;static int inv[127];if(!inv[1]){for(int j=1;j<127;j++)for(int k=1;k<127;k++)if(j*k%127==1){inv[j]=k;break;}}
 U h[2]{B0.l,B0.h};for(int b=0;b<2;b++)while(h[b]){int u=__builtin_ctzll(h[b])+64*b;h[b]&=h[b]-1;int v[8];for(int j=0;j<7;j++)v[j]=(u>>j)&1;v[7]=1;bool ins=false;for(int j=0;j<7;j++){if(!v[j])continue;if(pm>>j&1){int q=127-v[j];for(int k=j;k<8;k++)v[k]=(v[k]+q*E[j][k])%127;}else{int q=inv[v[j]];for(int k=j;k<8;k++)E[j][k]=v[k]*q%127;ins=true;pm|=1<<j;rank++;break;}}if(!ins&&v[7])return false;}
 int x[8]{};for(int j=6;j>=0;j--)if(pm>>j&1){int z=E[j][7];for(int i=j+1;i<7;i++)z-=E[j][i]*x[i];x[j]=(z%127+127)%127;}
 // Free variables fixed at zero = adjoin coordinate unit rows with right side 0.
 for(int d=1;d<=32;d++){H o{};o.d=d;int sum=0;for(int j=0;j<7;j++){int q=x[j]*d%127;if(q>63)q-=127;o.a[j]=q;sum+=q;}o.a[7]=2*d-sum;bool ok=true;for(int b=0;b<2;b++){U w=b?B0.h:B0.l;while(w){int u=__builtin_ctzll(w)+64*b;w&=w-1;int y=0;for(int j=0;j<7;j++)if(u>>j&1)y+=o.a[j];if(y!=d){ok=false;break;}}}if(ok){for(int u=1;u<128;u++){int y=0;for(int j=0;j<7;j++)if(u>>j&1)y+=o.a[j];if(y==d)(u<64?o.b.l:o.b.h)|=U(1)<<(u%64);}ans=o;return true;}}
 return false;
}
bool solve(const array<B,10>&T,int r,int hi,int sz){if(++nodes>lim)return false;if(!r)return !T[0].card();B all=T[r-1];if(r==1){H Z;if(!last_plane(all,Z))return false;int id=A.size();A.push_back(Z);stackx.push_back(id);gsol=stackx;return true;}const vector<int>*cand=&fc;int idx=-1;for(int j=0;j<128;j++)if(((j<64?all.l:all.h)>>(j%64))&1){if(idx<0||hit[j].size()<hit[idx].size())idx=j;}if(idx>=0)cand=&hit[idx];
 for(int i:*cand){if(i<hi)continue;if(cut[i]&&fixc[i])continue;B b=A[i].b;if((all-b).card())continue;array<B,10>t{};if(r>1){for(int j=0;j<r-1;j++)t[j]=T[j+1]|(T[j]-b);}stackx.push_back(i);fixc[i]++;if(r==1||solve(t,r-1,i,sz+1)){gsol=stackx;return true;}fixc[i]--;stackx.pop_back();if(nodes>lim)return false;}
 return false;}
int main(int ac,char**av){k=atoi(av[1]);m=atoi(av[2]);L=atoi(av[3]);lim=atoi(av[4]);ifstream z(av[5]);int dd;z>>dd;H s;while(cin>>s.b.l>>s.b.h>>s.d){vector<int>key{s.d};for(int&i:s.a){cin>>i;key.push_back(i);}int i=A.size();ID[key]=i;fc.push_back(i);A.push_back(s);cut.push_back(s.b.card()==64);for(int p=1;p<128;p++)if(((p<64?s.b.l:s.b.h)>>(p%64))&1)hit[p].push_back(i);}
 vector<int>q(9);while(z>>q[0]){for(int i=1;i<9;i++)z>>q[i];assert(ID.count(q));old.push_back(ID[q]);}assert(old.size()==m);fixc.assign(A.size(),0);auto rnd=mt19937(atoi(av[7]));vector<int>mask;for(int h=0;h<(1<<m);h++)if(__builtin_popcount((unsigned)h)==L)mask.push_back(h);shuffle(mask.begin(),mask.end(),rnd);
 for(int h:mask){nodes=0;sub++;fill(fixc.begin(),fixc.end(),0);int d[128]{};vector<int>f;for(int j=0;j<m;j++)if(!(h>>j&1)){int i=old[j];f.push_back(i);fixc[i]++;B s=A[i].b;for(int p=1;p<128;p++)d[p]+=((p<64?s.l:s.h)>>(p%64))&1;}
 array<B,10>t{};bool ok=true;for(int p=1;p<128;p++){int e=k-d[p];if(e>L){ok=false;break;}for(int z=0;z<e;z++)(p<64?t[z].l:t[z].h)|=U(1)<<(p%64);}if(!ok)continue;stackx.clear();if(solve(t,L,0,0)){for(int i:gsol)f.push_back(i);assert(eqcover(f));cerr<<"found "<<k<<" "<<m<<" changes "<<L<<" parent "<<av[5]<<" subset "<<sub<<"\n";ofstream o(av[6]);o<<0<<"\n";for(int i:f){o<<A[i].d;for(int x:A[i].a)o<<" "<<x;o<<"\n";}return 0;}}
 cerr<<"no "<<k<<" "<<m<<" changes "<<L<<" parent "<<av[5]<<" subsets "<<sub<<"\n";}
