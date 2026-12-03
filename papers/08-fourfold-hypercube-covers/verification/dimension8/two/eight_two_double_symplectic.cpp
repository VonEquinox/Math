// Exact physical-basis enumeration, with mod-4 carry obstruction tested as soon as a row parity enters the span.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;using W=uint64_t;int lam[13],nh[13],yy[13][45],S[9],repr[256],sv[256];W pos[13][256],neg[13][256],sig[13][256],tg[13],psig[13][256];long long ar,rk;unordered_map<int,int>tet;
int L2,tar2,one2[256],sig2[256];
int ky(int x,int y,int z){return x*65536+y*256+z;}int tetmask(int a,int b,int c,int d){int xx[3]={a^d,b^d,c^d};sort(xx,xx+3);auto it=tet.find(ky(xx[0],xx[1],xx[2]));return it==tet.end()?0:it->second;}
void addtet(int t[4],int m){for(int j=0;j<4;j++){int a[3],k=0;for(int i=0;i<4;i++)if(i!=j)a[k++]=t[i]^t[j];sort(a,a+3);tet[ky(a[0],a[1],a[2])]|=m;}}
inline W red(W v,W*B){for(int i=0;i<40;i++)if(v>>i&1&&B[i])v^=B[i];return v;}inline void add3(W&a,W&b,W c,W d){W az=~(a|b),bz=~(c|d),e=(az&c)|(a&bz)|(b&d);b=(az&d)|(b&bz)|(a&c);a=e;}
int rk3(int r){W p[40]{},q[40]{};int n=0;for(int t:S){W a=pos[r][t],b=neg[r][t];while(a|b){int i=__builtin_ctzll(a|b);if(!p[i]){if(!(a>>i&1))swap(a,b);p[i]=a;q[i]=b;n++;break;}if(a>>i&1)add3(a,b,q[i],p[i]);else add3(a,b,p[i],q[i]);}}return n;}
int area(){int v=0;for(int r=0;r<13;r++){int h=repr[lam[r]],b=__builtin_popcount((unsigned)h),f=b+(b&1);if(f==8)v+=70;else if(f==6)v+=80;else if(f==4){int t[4],j=0;if(b&1)t[j++]=0;for(int k=0;k<8;k++)if(h>>k&1)t[j++]=S[k+1];v+=((tetmask(t[0],t[1],t[2],t[3])>>r)&1)?96:64;}else return 0;}return v;}
inline int extend(int a){if(repr[a]>=0)return 0;int h2=repr[L2^a];if(h2>=0 && (sig2[h2]^one2[a])!=tar2)return 0;for(int r=0;r<13;r++){int h=repr[lam[r]^a];if(h<0)continue;int b=__builtin_popcount((unsigned)h)+1,f=b+(b&1);if(f<4)return 0;W v=psig[r][h]^sig[r][a];if(v!=tg[r])return 0;}return 1;}
void push(int k,int a){S[k+1]=a;int n=1<<k;for(int i=0;i<n;i++)sig2[n+i]=sig2[i]^one2[a];for(int i=0;i<n;i++){int y=sv[i]^a;sv[n+i]=y;repr[y]=n+i;}if(k<7)for(int r=0;r<13;r++)for(int i=0;i<n;i++)psig[r][n+i]=psig[r][i]^sig[r][a];}
void pop(int k){int n=1<<k;for(int i=n;i<2*n;i++)repr[sv[i]]=-1;}
int Nact=0; vector<int> outs;long long cliq=0,act=0,outfull=0;int Lm;
void ou(int k,int posi){if(k==8){outfull++;if(area()<1020)return;ar++;for(int r=0;r<13;r++)if(rk3(r)>8)return;rk++;for(int a:S)cout<<a<<' ';cout<<'\n';return;}
 for(int i=posi;i<(int)outs.size();i++)if(extend(outs[i])){push(k,outs[i]);ou(k+1,i+1);pop(k);}}
void lift(const vector<int>&v){cliq++;for(int h=0;h<1<<(Nact-1);h++){int u=0,q=0;for(int i=0;i<Nact;i++)u^=v[i]^((h>>i&1)?Lm:0);if(!u)h|=1<<(Nact-1);else assert(u==Lm); // last bit determined, loop base restored below
 int hh=h;h&=(1<<(Nact-1))-1;for(int i=0;i<Nact;i++){int a=v[i]^((hh>>i&1)?Lm:0);if(!extend(a))break;push(i,a);q++;}if(q==Nact){act++;ou(q,0);}for(int i=q;i-->0;)pop(i);}}
bool orth[256][256];void clique(vector<int>&v,const vector<int>&poss){if((int)v.size()==Nact){lift(v);return;}for(int i=0;i<(int)poss.size();i++){if(v.size()+poss.size()-i<Nact)break;int z=poss[i];vector<int>nn;for(int j=i+1;j<(int)poss.size();j++)if(orth[z][poss[j]])nn.push_back(poss[j]);v.push_back(z);clique(v,nn);v.pop_back();}}
int main(int argc,char**argv){
 if(argc!=4){cerr<<"usage: "<<argv[0]<<" MODEL TETRAHEDRA FORMS\n";return 2;}
 ifstream f(argv[1]),t(argv[2]),ff(argv[3]);
 if(!f||!t||!ff){cerr<<"cannot open inputs\n";return 2;}
 for(int r=0;r<13;r++)f>>lam[r];for(int r=0;r<13;r++){f>>nh[r];int n=nh[r];assert(n>0&&n<=40);W B[40]{},target=0;for(int j=0;j<n;j++)f>>yy[r][j];for(int k=0;k<8;k++){W z=0;for(int j=0;j<n;j++)if(yy[r][j]>>k&1)z|=W(1)<<j;z=red(z,B);if(z)B[__builtin_ctzll(z)]=z;}
 for(int j=0;j<n;j++){int d=r<11?1:2,pc=__builtin_popcount((unsigned)(yy[r][j]&lam[r]));assert((d-pc)%2==0);if(((d-pc)/2)&1)target|=W(1)<<j;}
 tg[r]=red(target,B);for(int a=0;a<256;a++){W q=0;for(int j=0;j<n;j++){int z=__builtin_popcount((unsigned)(yy[r][j]&a));if(z&1)neg[r][a]|=W(1)<<j;else pos[r][a]|=W(1)<<j;if(z&2)q|=W(1)<<j;}sig[r][a]=red(q,B);}}
 int tt[4],ma;while(t>>tt[0]>>tt[1]>>tt[2]>>tt[3]>>ma)addtet(tt,ma);int cnt;ff>>cnt;assert(cnt==1);int den[2],rankf[2],seg[2][7],fm[2][7];ff>>den[0]>>den[1]>>rankf[0]>>rankf[1];assert(den[0]==1&&den[1]==1);
 for(int r=0;r<2;r++){for(int &x:seg[r])ff>>x;for(int &x:fm[r])ff>>x;}int i1=(rankf[0]<rankf[1]),i2=i1^1;Lm=lam[11+i1];L2=lam[11+i2];
 vector<int>E(128),R,RP,vv;int rows[128]{}, idx[256]{};
 for(int i=0;i<128;i++){for(int j=0;j<7;j++)if(i>>j&1){E[i]^=seg[i1][j];rows[i]^=fm[i1][j];}idx[E[i]]=i;if(!rows[i])R.push_back(E[i]);}
 for(int x=0;x<256;x++){int v=0;for(int i=0;i<7;i++)if(__builtin_parity((unsigned)(seg[i2][i]&x)))v|=1<<i;int k=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++,k++)if((v>>i)&(v>>j)&1)one2[x]|=1<<k;}
 int h=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++,h++)if(fm[i2][i]>>j&1)tar2|=1<<h;
 int e=__builtin_ctz((unsigned)R.size());Nact=8-e;assert(Nact==7||Nact==5);for(int x=0;x<256;x++){bool ok=1;for(int y:R)if(__builtin_parity((unsigned)(x&y)))ok=0;if(ok)RP.push_back(x);else outs.push_back(x);}for(int x:RP)if(x&&x<(x^Lm))vv.push_back(x);for(int x:vv){int yt=-1;for(int y:E){bool ok=1;for(int z:E)if(__builtin_parity((unsigned)(x&z))!=__builtin_parity((unsigned)(rows[idx[y]]&idx[z])))ok=0;if(ok){yt=y;break;}}assert(yt>=0);for(int a:vv)orth[x][a]=__builtin_parity((unsigned)(a&yt));}
 fill(repr,repr+256,-1);repr[0]=0;sv[0]=0;S[0]=0;vector<int>v;clique(v,vv);assert(cliq==(Nact==7?288:6));cerr<<"cliques "<<cliq<<" active "<<act<<" fullMod4 "<<outfull<<" area "<<ar<<" rankSurv "<<rk<<"\n";}
