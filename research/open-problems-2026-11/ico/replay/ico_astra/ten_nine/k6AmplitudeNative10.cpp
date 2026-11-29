/* Necessary face-subset recognition with surplus dictionary elements. No genericity assumptions in this face-only test.
 C++ finite backtracking, label subsets are actual circuits, global H acts solely on target labels.
 Input (n,#faces,face masks, #types, per-type circuit masks and verified swap permutations). */
#include <vector>
#include <array>
#include <set>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <numeric>
#include <cmath>
#include <limits>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <cstring>
#include <cstdint>
#include <cassert>
#include <tuple>
#include <utility>
#include <string>
#include <cstdlib>
#include <sstream>
#include <functional>
#include <queue>
#include <climits>

using namespace std;using M=uint64_t;M bit(int i){return 1ull<<i;}int sz(M m){return __builtin_popcountll(m);}
M geo[32][32][32],allowed[64],nearby[2048];bool geom0=true;int father0[11];int rootx(int i){while(father0[i]!=i)i=father0[i];return i;}int n,N,F,Fac[100],tarSz[100],chosen[40],c[64],member[40][100],dif;M tar[100],in[2048],all,unused,byF[100],unperm[64];int un[100];vector<int>inc[40];vector<vector<int>>gens;long long nodes,limit0;bool timeout0,reduce0=true;
// For a true 2-face and four retained circuits, store the unique intersecting closed diagonals.
M diagTarget[32][32][32],dPart[64][64][64][3];bool doCyclic=false;long long nd4=0,ncyc=0;
int chordix[32][32],cx[496][496],gl[386],gp[386];bool inT[386],outT[386],concur=false;vector<int>sl[64][64];int prunedCone=0,prunedMeet=0;bool putline(int T,int l){if(gl[T]<0){gl[T]=l;return true;}if(gl[T]==l)return true;int x=cx[gl[T]][l];if(!x){prunedMeet++;return false;}if((inT[T]&&x<0)||(outT[T]&&x>0)){prunedCone++;return false;}x=abs(x);if(gp[T]<0){gp[T]=x;return true;}if(gp[T]!=x){prunedMeet++;return false;}return true;}
// One label that owns two opposite original slack entries forces positive lower quotas at BOTH cross entries.
// Bounds and sums refer to real fractions, conservatively rounded DOWN before exact integer comparison.
bool qtOn=false,jointOn=false;int scaleQ,nof,ncells,mf[100];vector<int>realFs;vector<uint16_t>tabQ;uint16_t lowerQ[1024][11];int loadQ[1024],ownQ[1024];vector<int>listQ[11];struct ChQ{int cell,k,old;};vector<ChQ>histQ;vector<pair<int,int>>evQ;long long badPair,badJoint,badJointStrict;bool examplePrinted=false;string typeNow;
bool putQ(int h,int k,int r){if(lowerQ[h][k]>=r)return true;int old=lowerQ[h][k];if(loadQ[h]+r-old>scaleQ){badJoint++;if(r<scaleQ&&*max_element(lowerQ[h],lowerQ[h]+11)<scaleQ){badJointStrict++;if(!examplePrinted){cerr<<"two-or-more subunit contributions overdraw cell at face,row "<<h/n<<" vertex "<<h%n<<" labels before plus new: ";for(int i=0;i<11;i++)cerr<<lowerQ[h][i]<<",";cerr<<"new "<<k<<":"<<r<<" / "<<scaleQ<<" instance "<<typeNow<<" assignment ";for(int v=0;v<n;v++)if(chosen[v]>=0)cerr<<v<<":"<<c[chosen[v]]<<",";cerr<<endl;examplePrinted=true;}}return false;}
 histQ.push_back({h,k,old});loadQ[h]+=r-old;lowerQ[h][k]=r;return true;}
bool fullQ(int f,int v){if(member[v][f])return true;int h=mf[f]*n+v,x=c[chosen[v]]&~un[f];if(!x)return false;if(x&(x-1))return true;int k=__builtin_ctz(x);if(ownQ[h]>=0){assert(ownQ[h]==k);return true;}if(jointOn&&!putQ(h,k,scaleQ))return false;for(int p:listQ[k]){
 if(p/n==h/n||p%n==v)continue;int t=tabQ[h*ncells+p];if(t>scaleQ){badPair++;return false;}if(jointOn&&(!putQ(h-h%n+p%n,k,t)||!putQ(p-p%n+v,k,t)))return false;
 }ownQ[h]=k;listQ[k].push_back(h);evQ.emplace_back(h,k);return true;}
bool addCellQ(int t){for(int f:realFs)if(!member[t][f]&&!fullQ(f,t))return false;for(int f:inc[t])if(mf[f]>=0){for(int v=0;v<n;v++)if(v!=t&&chosen[v]>=0&&!member[v][f]&&!fullQ(f,v))return false;}return true;}
void rewindQ(int i,int j){while(evQ.size()>j){auto[h,k]=evQ.back();evQ.pop_back();assert(listQ[k].back()==h);listQ[k].pop_back();ownQ[h]=-1;}while(histQ.size()>i){auto[h,k,old]=histQ.back();histQ.pop_back();loadQ[h]-=lowerQ[h][k]-old;lowerQ[h][k]=old;}}
void initQ(){histQ.clear();evQ.clear();for(auto &x:listQ)x.clear();fill(ownQ,ownQ+1024,-1);fill(loadQ,loadQ+1024,0);memset(lowerQ,0,sizeof(lowerQ));}
void readQ(){ifstream f1(string("/tmp/ico_quotas")+to_string(n)+".list");int nn;f1>>nn>>nof>>scaleQ;assert(nn==n&&nof<=32&&scaleQ>0);vector<M>faces(nof);for(auto&f:faces)f1>>f;assert(f1);fill(mf,mf+100,-1);for(int f=0;f<F;f++){auto i=find(faces.begin(),faces.end(),tar[f]);if(i!=faces.end()){mf[f]=i-faces.begin();realFs.push_back(f);}}ncells=n*nof;tabQ.resize(ncells*ncells);ifstream f2(string("/tmp/ico_quotas")+to_string(n)+".bin",ios::binary);f2.read(reinterpret_cast<char*>(tabQ.data()),tabQ.size()*2);assert(f2&&ncells<=1024);}

bool sixOn=false;int tripleId[32][32][32],pairId[32][32],srcImage[64];M triPair[4960][496];long long sixNum,sixTrim,sixReject;
#include "gale_anchor_rank.hpp"
struct X6{int e[6];M mask;};vector<X6>sixdata;vector<int>sixlist[64];
void readsix(){ifstream f(string("/tmp/ico_signplanes")+to_string(n)+".dat");int nn,np;f>>nn>>np;assert(f&&nn==n);vector<pair<M,M>>hs(np);for(auto &[p,m]:hs)f>>p>>m;assert(f);int nw=(np+63)/64,npair=0;for(int i=0;i<n;i++)for(int j=0;j<i;j++)pairId[i][j]=pairId[j][i]=npair++;
 vector<array<int,3>>Tri;vector<M>masks;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++){int a[3]={i,j,k};int q=Tri.size();Tri.push_back({i,j,k});masks.push_back(bit(i)|bit(j)|bit(k));do{tripleId[a[0]][a[1]][a[2]]=q;}while(next_permutation(a,a+3));}
 int K=Tri.size();vector<vector<M>>pp(K,vector<M>(nw)),mm=pp,ps=pp,ms=pp;for(int i=0;i<K;i++)for(int k=0;k<np;k++){auto[p,m]=hs[k];M a=masks[i];int w=k/64;M b=bit(k%64);if(!(m&a)){pp[i][w]|=b;if(p&a)ps[i][w]|=b;}if(!(p&a)){mm[i][w]|=b;if(m&a)ms[i][w]|=b;}}
 long long good=0;for(int i=0;i<K;i++)for(int j=0;j<i;j++)if(!(masks[i]&masks[j])){bool sep=false;for(int k=0;k<nw;k++)if((ps[i][k]&mm[j][k])||(pp[i][k]&ms[j][k])){sep=true;break;}if(sep)continue;good++;
 for(int s=0;s<3;s++){auto a=Tri[i],b=Tri[j];triPair[i][pairId[b[(s+1)%3]][b[(s+2)%3]]]|=bit(b[s]);triPair[j][pairId[a[(s+1)%3]][a[(s+2)%3]]]|=bit(a[s]);}}
 cerr<<"target "<<n<<" triangle pairs with intersecting relative interiors "<<good<<endl;}
void setsix(){sixdata.clear();for(auto&v:sixlist)v.clear();sixNum=sixTrim=sixReject=0;for(int k0=0;k0<11;k0++)for(int k=0;k<k0;k++){int K=(1<<k)|(1<<k0);int e[11][11];memset(e,-1,sizeof(e));for(int s=0;s<N;s++)if(sz(c[s])==4&&(c[s]&K)==K){int a=c[s]^K,b=__builtin_ctz(a),d=__builtin_ctz(a^(1<<b));e[b][d]=e[d][b]=s;}
 int v[6];function<void(int,int)>walk=[&](int depth,int used){if(depth==6){if(v[1]>v[5]||e[v[5]][v[0]]<0)return;X6 x;x.mask=0;for(int q=0;q<6;q++){x.e[q]=e[v[q]][v[(q+1)%6]];x.mask|=bit(x.e[q]);}assert(sz(x.mask)==6);int id=sixdata.size();sixdata.push_back(x);for(int s:x.e)sixlist[s].push_back(id);return;}
 for(int j=v[0]+1;j<11;j++)if(!(used&(1<<j))&&e[v[depth-1]][j]>=0){v[depth]=j;walk(depth+1,used|(1<<j));}};for(v[0]=0;v[0]<11;v[0]++)walk(1,1<<v[0]);}
 sixNum=sixdata.size();}
bool appliesSix(int s,M assigned){for(int id:sixlist[s]){auto&x=sixdata[id];int q=sz(x.mask&assigned);if(q<5)continue;int a[2][3],len[2]={},miss=-1;for(int i=0;i<6;i++){int j=srcImage[x.e[i]];if(j<0)miss=x.e[i];else a[i%2][len[i%2]++]=j;}int i=len[0]==3?0:1,j=1-i;assert(len[i]==3&&len[j]>=2);M test=triPair[tripleId[a[i][0]][a[i][1]][a[i][2]]][pairId[a[j][0]][a[j][1]]];if(q==6){if(!(test&bit(a[j][2]))){sixReject++;return false;}}else{assert(miss>=0);if(allowed[miss]&~test)sixTrim++;allowed[miss]&=test;}}
 return true;}

// Omitted circuits are not unconstrained dummies: every one has some image in the target and must respect all pulled-back faces simultaneously.
bool fiberOn=false;M facImg[64];unordered_map<M,vector<int>>fSuper;long long fiberEmpty=0,fiberCap=0,fiberAdded=0;string fiberName;bool fiberPrinted=false;
const vector<int>& superImg(M z){auto it=fSuper.find(z);if(it!=fSuper.end())return it->second;vector<int>q;for(int f=0;f<F;f++)if((z&~tar[f])==0)q.push_back(f);return fSuper.emplace(z,move(q)).first->second;}
bool fiberClose(int s,int t,M used,const int*oldU){
 int cq[512],len=0,top=0;bool inQ[64]={};auto push=[&](int h){if(!inQ[h]){inQ[h]=true;cq[len++]=h;assert(len<511);}};
 auto adjust=[&](int f,int from,int to){if(from==to)return true;M a=in[to],b=in[from];if(sz(a)>tarSz[f]+dif||(a&used&~byF[f])){fiberCap++;return false;}for(M v=a&~b;v;v&=v-1){int h=__builtin_ctzll(v);M z=facImg[h]&tar[f];if(!z){fiberEmpty++;if(!fiberPrinted&&srcImage[h]<0){cerr<<"omitted true circuit impossible c="<<c[h]<<" previous image mask "<<facImg[h]<<" newly forced face "<<tar[f]<<" instance "<<typeNow<<" assignment ";for(int j=0;j<n;j++)if(chosen[j]>=0)cerr<<j<<":"<<c[chosen[j]]<<",";cerr<<endl;fiberPrinted=true;}return false;}if(z!=facImg[h]){facImg[h]=z;push(h);}}return true;};
 if(!(facImg[s]&bit(t)))return false;if(facImg[s]!=bit(t)){facImg[s]=bit(t);push(s);}for(int f:inc[t])if(!adjust(f,oldU[f],un[f]))return false;
 while(top<len){int h=cq[top++];inQ[h]=false;M z=facImg[h];assert(z);for(int f:superImg(z)){int old=un[f];int v=old|c[h];if(old!=v){un[f]=v;fiberAdded++;if(!adjust(f,old,v))return false;}}}
 for(int h=0;h<N;h++)allowed[h]&=facImg[h];return true;}

bool tenOn=false;M domAll[32],cWith[11];int tenN,rsz[2],minSize[2],tenTick=0,wasTen[2000];long long tenRef=0,hallRef=0;vector<M>tenMasks[2];unordered_map<M,vector<short>> memoMiss[2];
const vector<short>& misses(int side,M m){static const vector<short>z;if(sz(m)>rsz[side]-minSize[side])return z;auto &H=memoMiss[side];auto it=H.find(m);if(it!=H.end())return it->second;vector<short>K;for(int i=0;i<tenN;i++)if(!(tenMasks[side][i]&m))K.push_back(i);return H.emplace(m,move(K)).first->second;}
void readTen(){ifstream f(string("/tmp/ico_tencheck")+to_string(n)+".dat");int nn;f>>tenN>>nn;assert(nn==n&&tenN<=2000);rsz[0]=nof;rsz[1]=n;minSize[0]=minSize[1]=64;for(int i=0;i<tenN;i++)for(int j=0;j<2;j++){M m;f>>m;tenMasks[j].push_back(m);minSize[j]=min(minSize[j],sz(m));}assert(f);}
bool checkTen(M u){M CC[11]={};for(int t=0;t<n;t++){M v;if(chosen[t]>=0)v=bit(chosen[t]);else v=domAll[t];for(int k=0;k<11;k++)if(v&cWith[k])CC[k]|=bit(t);}M RR[11];fill(RR,RR+11,bit(nof)-1);for(int f:realFs)for(int z=un[f];z;z&=z-1)RR[__builtin_ctz(z)]&=~bit(mf[f]);if(++tenTick>=100000000){tenTick=1;fill(wasTen,wasTen+tenN,0);}for(int k=0;k<11;k++){
 auto &a=misses(0,RR[k]);auto &b=misses(1,CC[k]);int i=0,j=0,prev=-1;while(i<a.size()||j<b.size()){int z;if(i<a.size()&&(j>=b.size()||a[i]<b[j]))z=a[i++];else z=b[j++];if(z==prev)continue;prev=z;if(wasTen[z]==tenTick){tenRef++;return false;}wasTen[z]=tenTick;}}
 return true;}
bool exactHall(M T){int used[64];fill(used,used+N,-1);vector<int>ord;for(M a=T;a;a&=a-1)ord.push_back(__builtin_ctzll(a));sort(ord.begin(),ord.end(),[&](int a,int b){return sz(domAll[a])<sz(domAll[b]);});M seen;auto aug=[&](auto&&self,int t)->bool{for(M m=domAll[t]&~seen;m;m&=m-1){int j=__builtin_ctzll(m);if(seen&bit(j))continue;seen|=bit(j);if(used[j]<0||self(self,used[j])){used[j]=t;return true;}}return false;};for(int t:ord){seen=0;if(!aug(aug,t)){hallRef++;return false;}}return true;}

M domain(int t,M used){
 M av=unused&~used; if(geom0)for(M z=av;z;z&=z-1){int i=__builtin_ctzll(z);if(!(allowed[i]&bit(t)))av^=bit(i);}
 for(int i=0;i<F;i++)if(!member[t][i])av&=~in[un[i]];
 if(!av)return 0;
 for(int i:inc[t]){
  M out=used^byF[i];int v=un[i];
  for(M z=av;z;z&=z-1){int s=__builtin_ctzll(z);M h=in[v|c[s]];if((h&out)||sz(h)>tarSz[i]+dif)av^=bit(s);}
  if(!av)return 0;
 }
 return av;
}

// Every local relation vanishes on ALL label slots in the linear span of the chosen quotient circuit.
// 32 true original facet rows, 30 target columns. Propagating zero support across a+b=c+d is monotone and exact as a NECESSITY.
using UM=uint32_t;UM pp[30],nn[30],BJ[30];int carrier[64];M shortmask;
// Metric-free two-sided stress closure. r_v=beta_v(b_l) across l: vanishing on any spanning subfamily propagates horizontally.
// For each label-column, K^T r=0, so any coloop among not-yet-zero stress rows also vanishes. Optional supports are never made positive.
M mustNative=0;int signedSide[64];
int JSsp[2048],JSco[32768],JSg[30],JSside[30];UM JSphys[32768],JSa[32768],JSb[32768];int needJS=9;long long JSreject=0,JSadd=0;
void JSread(){ifstream f("/tmp/ico_joint_stress.dat");for(int k=0;k<15;k++)for(int s=0;s<2;s++){int j;f>>j;JSg[j]=k;JSside[j]=s;}
 for(int&i:JSco)f>>i;assert(f);if(auto s=getenv("ICO_MINFAILED"))needJS=atoi(s);assert(needJS>=9&&needJS<=11);
 for(int m=1;m<32768;m++){int b=__builtin_ctz(m),lo=m^(1<<b);JSphys[m]=JSphys[lo];for(int j=0;j<30;j++)if(JSg[j]==b)JSphys[m]|=1u<<j;
 int j=b;JSa[m]=JSa[lo]|1u<<(JSg[j]+15*JSside[j]);j=b+15;JSb[m]=JSb[lo]|1u<<(JSg[j]+15*JSside[j]);}}
UM JSallowed(UM t){UM w=JSa[t&32767]|JSb[t>>15],a=w&32767,b=w>>15;return t&JSphys[(a&b)|JSco[a|b]];}
bool JSclose(M used,UM*eq){constexpr UM total=(1u<<30)-1;int row[30];for(int v=0;v<30;v++){
 int s=chosen[v];if(s>=0)row[v]=carrier[s];else{int z=2047;for(M a=(unused&~used)&shortmask;a;a&=a-1){int h=__builtin_ctzll(a);if(allowed[h]&bit(v))z&=carrier[h];}row[v]=z;}}
 for(;;){bool change=false;fill(eq,eq+11,0);for(int v=0;v<30;v++)for(int h=row[v];h;h&=h-1)eq[__builtin_ctz(h)]|=1u<<v;
 for(int l=0;l<11;l++){UM free=total^eq[l],z=free^JSallowed(free);for(UM y=z;y;y&=y-1)row[__builtin_ctz(y)]|=1<<l;if(z){change=true;JSadd+=__builtin_popcount(z);}}
 if(!change)break;int poss=0;for(int v=0;v<30;v++){row[v]=JSsp[row[v]];poss+=row[v]!=2047;}if(poss<needJS){JSreject++;return false;}}
 for(int v=0;v<30;v++){int s=chosen[v];if(s>=0&&(mustNative&bit(s))&&(row[v]&~carrier[s])){JSreject++;return false;}if(s<0){for(M a=mustNative&~used;a;a&=a-1){int j=__builtin_ctzll(a);if(row[v]&~carrier[j])allowed[j]&=~bit(v);}}}
 // Maximum distinct failure count by actual circuit assignment: assigned targets fixed; omitted rows cannot each spend the same short circuit.
 int taken=0,freeT=0;for(int v=0;v<30;v++)if(row[v]!=2047){if(chosen[v]>=0)taken++;else freeT++;}if(taken+min(freeT,sz(unused&~used&shortmask))<needJS){JSreject++;return false;}
 // Hall on actual genuine-failure eligibility, with source and target both DISTINCT. An absent upper completion is never treated as a positive factor contribution.
 int remaining=needJS-taken;if(remaining>0){M edges[30]{};for(int v=0;v<30;v++)if(chosen[v]<0&&row[v]!=2047){for(M z=unused&~used&shortmask;z;z&=z-1){int r=__builtin_ctzll(z);if((allowed[r]&bit(v))&&JSsp[row[v]|carrier[r]]!=2047)edges[v]|=bit(r);}}
 auto mu=[&](int skipV,int skipS){int pre[64];fill(pre,pre+64,-1);int cnt=0;for(int v=0;v<30;v++)if(v!=skipV&&edges[v]){M seen=skipS<0?0:bit(skipS);auto aug=[&](auto&&self,int x)->bool{for(M r=edges[x]&~seen;r;r&=r-1){int i=__builtin_ctzll(r);if(seen&bit(i))continue;seen|=bit(i);if(pre[i]<0||self(self,pre[i])){pre[i]=x;return true;}}return false;};if(aug(aug,v))cnt++;if(cnt>=remaining)return remaining;}return cnt;};
 if(mu(-1,-1)<remaining){JSreject++;return false;}
 if(sz(used)%5==0&&sz(used)>=5&&sz(unused&~used&shortmask)<=remaining+1){for(int v=0;v<30;v++)if(chosen[v]<0){if(mu(v,-1)<remaining)for(M h=unused&~used&~edges[v];h;h&=h-1)allowed[__builtin_ctzll(h)]&=~bit(v);
 for(M h=unused&~used&shortmask;h;h&=h-1){int r=__builtin_ctzll(h);if((allowed[r]&bit(v))&&mu(v,r)+((edges[v]>>r)&1)<remaining)allowed[r]&=~bit(v);}}}}
 return true;}

#include "eight_virtual_intersections.hpp"
long long gfail=0,gpriv=0,shortfail=0;void gread(){JSread();ifstream f("/tmp/ico_sixP_balances.dat");for(int j=0;j<30;j++){f>>pp[j]>>nn[j];BJ[j]=pp[j]|nn[j];assert(__builtin_popcount(BJ[j])==4);}assert(f);}
UM close0(UM E,UM z){for(;;){UM zz=z;for(UM v=E;v;v&=v-1){int j=__builtin_ctz(v);if((pp[j]&~z)==0)z|=nn[j];if((nn[j]&~z)==0)z|=pp[j];}if(z==zz)return z;}}
bool gtest(M used){if(!virtualCheck(used))return false;int selectedshort=sz(used&shortmask);if(selectedshort+min(n-sz(used),sz(unused&~used&shortmask))<needJS){shortfail++;return false;}
 UM eq[11]={},zz[11]={};if(!JSclose(used,eq))return false;
 for(int f:realFs)for(int t=un[f];t;t&=t-1)zz[__builtin_ctz(t)]|=1u<<mf[f];
 for(int l=0;l<11;l++){zz[l]=close0(eq[l],zz[l]);if(zz[l]==~0u){gfail++;return false;}}
 for(int v=0;v<30;v++){int c0=chosen[v];M check=c0>=0?(bit(c0)&mustNative):(mustNative&~used);int pAllow=0,nAllow=0;for(int l=0;l<11;l++){if(pp[v]&~zz[l])pAllow|=1<<l;if(nn[v]&~zz[l])nAllow|=1<<l;}for(M x=check;x;x&=x-1){int j=__builtin_ctzll(x),p=signedSide[j],m=(2047^carrier[j])^p;bool fwd=!(p&~pAllow)&&!(m&~nAllow);bool rev=!(p&~nAllow)&&!(m&~pAllow);if(!fwd&&!rev){if(c0>=0){gfail++;return false;}allowed[j]&=~bit(v);}}}
 int facCount[32]{};for(int j=0;j<n;j++)for(UM t=BJ[j];t;t&=t-1)facCount[__builtin_ctz(t)]++;UM CR[11]{};for(int j=0;j<n;j++){M possible=chosen[j]>=0?bit(chosen[j]):0;if(chosen[j]<0){for(M a=unused&~used;a;a&=a-1){int i=__builtin_ctzll(a);if(allowed[i]&bit(j))possible|=bit(i);}}for(int k=0;k<11;k++)if(possible&cWith[k])CR[k]|=1u<<j;}
 for(int side=0;side<2;side++){int I[11],ns=0;UM V[11];for(int k=0;k<11;k++){UM M=side?CR[k]:~zz[k];int pc=__builtin_popcount(M);if(pc<=1){gfail++;return false;}if(pc<=11)I[ns]=k,V[ns++]=M;}
 auto gHall=[&](auto&&f,int at,int nt,UM mask)->bool{for(int i=at;i<ns;i++){UM u=mask|V[i];int p=__builtin_popcount(u);if(nt+1>=2&&p<=nt+1)return false;if(p<=(nt+ns-i)&&!f(f,i+1,nt+1,u))return false;}return true;};if(!gHall(gHall,0,0,0)){gfail++;return false;}}
 array<vector<int>,11>priv;
 for(int j=0;j<n;j++)if(chosen[j]>=0){int x=c[chosen[j]];UM reached=0,over=0;for(int t=x;t;t&=t-1){UM r=~zz[__builtin_ctz(t)];over|=r&reached;reached|=r;}if((reached|BJ[j])!=~0u){gfail++;return false;}
 for(int t=x;t;t&=t-1){int l=__builtin_ctz(t);for(UM v=~(over|zz[l]|BJ[j]);v;v&=v-1){int e=__builtin_ctz(v)*n+j;for(int k:priv[l])if(tabQ[e*ncells+k]>scaleQ){gpriv++;return false;}priv[l].push_back(e);}}}
 int still=0;if(sz(used)<=17||sz(used)%3==0){for(int j=0;j<n;j++)if(chosen[j]<0){UM v=1u<<j,opt[11];for(int l=0;l<11;l++)opt[l]=~close0(eq[l],zz[l]|BJ[j]);bool any=false,maybe=false;
 for(M h=unused&~used;h;h&=h-1){int s=__builtin_ctzll(h);if(!(allowed[s]&v))continue;bool ok=true;UM found=0;for(int k=c[s];k;k&=k-1){UM r=opt[__builtin_ctz(k)];if(!r){ok=false;break;}found|=r;}if(!ok||(found|BJ[j])!=~0u)allowed[s]&=~M(v);else{any=true;maybe|=sz(c[s])<4;}}
 if(!any){gfail++;return false;}still+=maybe;}}
 else still=30;
 if(selectedshort+still<needJS){shortfail++;return false;}return true;}

int Tgroup[120][30]={{0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29},{0,1,2,3,5,4,9,19,14,6,22,17,15,25,8,12,28,11,21,7,26,18,10,29,27,13,20,24,16,23},{0,1,3,2,4,5,12,10,20,15,7,23,6,16,26,9,13,29,24,22,8,27,19,11,18,28,14,21,25,17},{0,1,3,2,5,4,15,22,26,12,19,29,9,28,20,6,25,23,27,10,14,24,7,17,21,16,8,18,13,11},{1,0,2,3,4,5,18,13,11,21,16,8,24,7,17,27,10,14,6,25,23,9,28,20,12,19,29,15,22,26},{1,0,2,3,5,4,21,25,17,18,28,14,27,19,11,24,22,8,9,13,29,6,16,26,15,7,23,12,10,20},{1,0,3,2,4,5,24,16,23,27,13,20,18,10,29,21,7,26,12,28,11,15,25,8,6,22,17,9,19,14},{1,0,3,2,5,4,27,28,29,24,25,26,21,22,23,18,19,20,15,16,17,12,13,14,9,10,11,6,7,8},{2,3,4,5,0,1,8,6,7,11,9,10,14,12,13,17,15,16,20,18,19,23,21,22,26,24,25,29,27,28},{2,3,4,5,1,0,11,18,13,8,21,16,17,24,7,14,27,10,23,6,25,20,9,28,29,12,19,26,15,22},{2,3,5,4,0,1,14,9,19,17,6,22,8,15,25,11,12,28,26,21,7,29,18,10,20,27,13,23,24,16},{2,3,5,4,1,0,17,21,25,14,18,28,11,27,19,8,24,22,29,9,13,26,6,16,23,15,7,20,12,10},{3,2,4,5,0,1,20,12,10,23,15,7,26,6,16,29,9,13,8,24,22,11,27,19,14,18,28,17,21,25},{3,2,4,5,1,0,23,24,16,20,27,13,29,18,10,26,21,7,11,12,28,8,15,25,17,6,22,14,9,19},{3,2,5,4,0,1,26,15,22,29,12,19,20,9,28,23,6,25,14,27,10,17,24,7,8,21,16,11,18,13},{3,2,5,4,1,0,29,27,28,26,24,25,23,21,22,20,18,19,17,15,16,14,12,13,11,9,10,8,6,7},{4,5,0,1,2,3,7,8,6,10,11,9,13,14,12,16,17,15,19,20,18,22,23,21,25,26,24,28,29,27},{4,5,0,1,3,2,10,20,12,7,23,15,16,26,6,13,29,9,22,8,24,19,11,27,28,14,18,25,17,21},{4,5,1,0,2,3,13,11,18,16,8,21,7,17,24,10,14,27,25,23,6,28,20,9,19,29,12,22,26,15},{4,5,1,0,3,2,16,23,24,13,20,27,10,29,18,7,26,21,28,11,12,25,8,15,22,17,6,19,14,9},{5,4,0,1,2,3,19,14,9,22,17,6,25,8,15,28,11,12,7,26,21,10,29,18,13,20,27,16,23,24},{5,4,0,1,3,2,22,26,15,19,29,12,28,20,9,25,23,6,10,14,27,7,17,24,16,8,21,13,11,18},{5,4,1,0,2,3,25,17,21,28,14,18,19,11,27,22,8,24,13,29,9,16,26,6,7,23,15,10,20,12},{5,4,1,0,3,2,28,29,27,25,26,24,22,23,21,19,20,18,16,17,15,13,14,12,10,11,9,7,8,6},{6,27,10,25,14,23,0,20,8,24,2,15,19,22,4,11,21,28,26,12,7,16,13,5,9,3,18,1,17,29},{6,27,10,25,23,14,24,12,4,0,13,28,11,3,8,19,17,15,16,20,18,26,2,29,1,22,7,9,21,5},{6,27,25,10,14,23,19,2,7,11,20,5,0,21,18,24,22,29,9,13,8,1,12,15,26,17,4,16,3,28},{6,27,25,10,23,14,11,13,18,19,12,29,24,17,7,0,3,5,1,2,4,9,20,28,16,21,8,26,22,15},{7,28,11,26,12,21,4,18,6,25,0,16,20,23,2,9,22,29,24,13,8,17,14,3,10,1,19,5,15,27},{7,28,11,26,21,12,25,13,2,4,14,29,9,1,6,20,15,16,17,18,19,24,0,27,5,23,8,10,22,3},{7,28,26,11,12,21,20,0,8,9,18,3,4,22,19,25,23,27,10,14,6,5,13,16,24,15,2,17,1,29},{7,28,26,11,21,12,9,14,19,20,13,27,25,15,8,4,1,3,5,0,2,10,18,29,17,22,6,24,23,16},{8,29,9,24,13,22,2,19,7,26,4,17,18,21,0,10,23,27,25,14,6,15,12,1,11,5,20,3,16,28},{8,29,9,24,22,13,26,14,0,2,12,27,10,5,7,18,16,17,15,19,20,25,4,28,3,21,6,11,23,1},{8,29,24,9,13,22,18,4,6,10,19,1,2,23,20,26,21,28,11,12,7,3,14,17,25,16,0,15,5,27},{8,29,24,9,22,13,10,12,20,18,14,28,26,16,6,2,5,1,3,4,0,11,19,27,15,23,7,25,21,17},{9,24,13,22,8,29,7,2,19,17,26,4,0,18,21,27,10,23,6,25,14,1,15,12,20,11,5,28,3,16},{9,24,13,22,29,8,17,25,21,7,15,23,27,11,19,0,3,4,1,2,5,6,26,16,28,18,14,20,10,12},{9,24,22,13,8,29,0,26,14,27,2,12,7,10,5,17,18,16,20,15,19,28,25,4,6,3,21,1,11,23},{9,24,22,13,29,8,27,15,5,0,25,16,17,3,14,7,11,12,28,26,21,20,2,23,1,10,19,6,18,4},{10,25,14,23,6,27,8,0,20,15,24,2,4,19,22,28,11,21,7,26,12,5,16,13,18,9,3,29,1,17},{10,25,14,23,27,6,15,26,22,8,16,21,28,9,20,4,1,2,5,0,3,7,24,17,29,19,12,18,11,13},{10,25,23,14,6,27,4,24,12,28,0,13,8,11,3,15,19,17,18,16,20,29,26,2,7,1,22,5,9,21},{10,25,23,14,27,6,28,16,3,4,26,17,15,1,12,8,9,13,29,24,22,18,0,21,5,11,20,7,19,2},{11,26,12,21,7,28,6,4,18,16,25,0,2,20,23,29,9,22,8,24,13,3,17,14,19,10,1,27,5,15},{11,26,12,21,28,7,16,24,23,6,17,22,29,10,18,2,5,0,3,4,1,8,25,15,27,20,13,19,9,14},{11,26,21,12,7,28,2,25,13,29,4,14,6,9,1,16,20,15,19,17,18,27,24,0,8,5,23,3,10,22},{11,26,21,12,28,7,29,17,1,2,24,15,16,5,13,6,10,14,27,25,23,19,4,22,3,9,18,8,20,0},{12,21,7,28,11,26,18,6,4,0,16,25,23,2,20,22,29,9,13,8,24,14,3,17,1,19,10,15,27,5},{12,21,7,28,26,11,0,8,20,18,3,9,22,19,4,23,27,25,14,6,10,13,16,5,15,2,24,1,29,17},{12,21,28,7,11,26,23,16,24,22,6,17,18,29,10,0,2,5,1,3,4,15,8,25,13,27,20,14,19,9},{12,21,28,7,26,11,22,3,10,23,8,5,0,27,24,18,19,17,15,16,20,1,6,9,14,29,4,13,2,25},{13,22,8,29,9,24,19,7,2,4,17,26,21,0,18,23,27,10,14,6,25,12,1,15,5,20,11,16,28,3},{13,22,8,29,24,9,4,6,18,19,1,10,23,20,2,21,28,26,12,7,11,14,17,3,16,0,25,5,27,15},{13,22,29,8,9,24,21,17,25,23,7,15,19,27,11,4,0,3,5,1,2,16,6,26,14,28,18,12,20,10},{13,22,29,8,24,9,23,1,11,21,6,3,4,28,25,19,20,15,16,17,18,5,7,10,12,27,2,14,0,26},{14,23,6,27,10,25,20,8,0,2,15,24,22,4,19,21,28,11,12,7,26,13,5,16,3,18,9,17,29,1},{14,23,6,27,25,10,2,7,19,20,5,11,21,18,0,22,29,24,13,8,9,12,15,1,17,4,26,3,28,16},{14,23,27,6,10,25,22,15,26,21,8,16,20,28,9,2,4,1,3,5,0,17,7,24,12,29,19,13,18,11},{14,23,27,6,25,10,21,5,9,22,7,1,2,29,26,20,18,16,17,15,19,3,8,11,13,28,0,12,4,24},{15,18,16,19,17,20,29,28,27,10,9,11,21,23,22,0,2,4,1,3,5,12,14,13,25,24,26,8,7,6},{15,18,16,19,20,17,10,3,22,29,14,4,0,24,27,21,7,11,12,28,26,1,9,6,8,23,5,25,2,13},{15,18,19,16,17,20,21,9,5,0,28,13,29,2,26,10,23,6,25,14,27,8,3,11,1,7,22,12,24,4},{15,18,19,16,20,17,0,14,26,21,3,6,10,7,5,29,24,13,8,9,22,25,28,4,12,2,27,1,23,11},{16,19,17,20,15,18,27,29,28,11,10,9,22,21,23,4,0,2,5,1,3,13,12,14,26,25,24,6,8,7},{16,19,17,20,18,15,11,1,23,27,12,2,4,25,28,22,8,9,13,29,24,5,10,7,6,21,3,26,0,14},{16,19,20,17,15,18,22,10,3,4,29,14,27,0,24,11,21,7,26,12,28,6,1,9,5,8,23,13,25,2},{16,19,20,17,18,15,4,12,24,22,1,7,11,8,3,27,25,14,6,10,23,26,29,2,13,0,28,5,21,9},{17,20,15,18,16,19,28,27,29,9,11,10,23,22,21,2,4,0,3,5,1,14,13,12,24,26,25,7,6,8},{17,20,15,18,19,16,9,5,21,28,13,0,2,26,29,23,6,10,14,27,25,3,11,8,7,22,1,24,4,12},{17,20,18,15,16,19,23,11,1,2,27,12,28,4,25,9,22,8,24,13,29,7,5,10,3,6,21,14,26,0},{17,20,18,15,19,16,2,13,25,23,5,8,9,6,1,28,26,12,7,11,21,24,27,0,14,4,29,3,22,10},{18,15,16,19,17,20,1,23,11,12,2,27,25,28,4,8,9,22,29,24,13,10,7,5,21,3,6,0,14,26},{18,15,16,19,20,17,12,24,4,1,7,22,8,3,11,25,14,27,10,23,6,29,2,26,0,28,13,21,9,5},{18,15,19,16,17,20,25,2,13,8,23,5,1,9,6,12,28,26,21,7,11,0,24,27,29,14,4,10,3,22},{18,15,19,16,20,17,8,7,6,25,24,26,12,14,13,1,3,5,0,2,4,21,23,22,10,9,11,29,28,27},{19,16,17,20,15,18,5,21,9,13,0,28,26,29,2,6,10,23,27,25,14,11,8,3,22,1,7,4,12,24},{19,16,17,20,18,15,13,25,2,5,8,23,6,1,9,26,12,28,11,21,7,27,0,24,4,29,14,22,10,3},{19,16,20,17,15,18,26,0,14,6,21,3,5,10,7,13,29,24,22,8,9,4,25,28,27,12,2,11,1,23},{19,16,20,17,18,15,6,8,7,26,25,24,13,12,14,5,1,3,4,0,2,22,21,23,11,10,9,27,29,28},{20,17,15,18,16,19,3,22,10,14,4,29,24,27,0,7,11,21,28,26,12,9,6,1,23,5,8,2,13,25},{20,17,15,18,19,16,14,26,0,3,6,21,7,5,10,24,13,29,9,22,8,28,4,25,2,27,12,23,11,1},{20,17,18,15,16,19,24,4,12,7,22,1,3,11,8,14,27,25,23,6,10,2,26,29,28,13,0,9,5,21},{20,17,18,15,19,16,7,6,8,24,26,25,14,13,12,3,5,1,2,4,0,23,22,21,9,11,10,28,27,29},{21,12,7,28,11,26,13,2,25,14,29,4,1,6,9,15,16,20,18,19,17,0,27,24,23,8,5,22,3,10},{21,12,7,28,26,11,14,19,9,13,27,20,15,8,25,1,3,4,0,2,5,18,29,10,22,6,17,23,16,24},{21,12,28,7,11,26,1,29,17,15,2,24,13,16,5,14,6,10,23,27,25,22,19,4,18,3,9,0,8,20},{21,12,28,7,26,11,15,27,5,1,19,10,14,3,17,13,8,24,22,29,9,23,2,20,0,16,25,18,6,4},{22,13,8,29,9,24,14,0,26,12,27,2,5,7,10,16,17,18,19,20,15,4,28,25,21,6,3,23,1,11},{22,13,8,29,24,9,12,20,10,14,28,18,16,6,26,5,1,2,4,0,3,19,27,11,23,7,15,21,17,25},{22,13,29,8,9,24,5,27,15,16,0,25,14,17,3,12,7,11,21,28,26,23,20,2,19,1,10,4,6,18},{22,13,29,8,24,9,16,28,3,5,20,11,12,1,15,14,6,25,23,27,10,21,0,18,4,17,26,19,7,2},{23,14,6,27,10,25,12,4,24,13,28,0,3,8,11,17,15,19,20,18,16,2,29,26,22,7,1,21,5,9},{23,14,6,27,25,10,13,18,11,12,29,19,17,7,24,3,5,0,2,4,1,20,28,9,21,8,16,22,15,26},{23,14,27,6,10,25,3,28,16,17,4,26,12,15,1,13,8,9,22,29,24,21,18,0,20,5,11,2,7,19},{23,14,27,6,25,10,17,29,1,3,18,9,13,5,16,12,7,26,21,28,11,22,4,19,2,15,24,20,8,0},{24,9,13,22,8,29,6,18,4,1,10,19,20,2,23,28,26,21,7,11,12,17,3,14,0,25,16,27,15,5},{24,9,13,22,29,8,1,11,23,6,3,21,28,25,4,20,15,19,17,18,16,7,10,5,27,2,12,0,26,14},{24,9,22,13,8,29,20,10,12,28,18,14,6,26,16,1,2,5,0,3,4,27,11,19,7,15,23,17,25,21},{24,9,22,13,29,8,28,3,16,20,11,5,1,15,12,6,25,14,27,10,23,0,18,21,17,26,4,7,2,19},{25,10,14,23,6,27,7,19,2,5,11,20,18,0,21,29,24,22,8,9,13,15,1,12,4,26,17,28,16,3},{25,10,14,23,27,6,5,9,21,7,1,22,29,26,2,18,16,20,15,19,17,8,11,3,28,0,13,4,24,12},{25,10,23,14,6,27,18,11,13,29,19,12,7,24,17,5,0,3,4,1,2,28,9,20,8,16,21,15,26,22},{25,10,23,14,27,6,29,1,17,18,9,3,5,16,13,7,26,12,28,11,21,4,19,22,15,24,2,8,0,20},{26,11,12,21,7,28,8,20,0,3,9,18,19,4,22,27,25,23,6,10,14,16,5,13,2,24,15,29,17,1},{26,11,12,21,28,7,3,10,22,8,5,23,27,24,0,19,17,18,16,20,15,6,9,1,29,4,14,2,25,13},{26,11,21,12,7,28,19,9,14,27,20,13,8,25,15,3,4,1,2,5,0,29,10,18,6,17,22,16,24,23},{26,11,21,12,28,7,27,5,15,19,10,1,3,17,14,8,24,13,29,9,22,2,20,23,16,25,0,6,4,18},{27,6,10,25,14,23,26,22,15,16,21,8,9,20,28,1,2,4,0,3,5,24,17,7,19,12,29,11,13,18},{27,6,10,25,23,14,16,3,28,26,17,4,1,12,15,9,13,8,24,22,29,0,21,18,11,20,5,19,2,7},{27,6,25,10,14,23,9,21,5,1,22,7,26,2,29,16,20,18,19,17,15,11,3,8,0,13,28,24,12,4},{27,6,25,10,23,14,1,17,29,9,3,18,16,13,5,26,12,7,11,21,28,19,22,4,24,2,15,0,20,8},{28,7,11,26,12,21,24,23,16,17,22,6,10,18,29,5,0,2,4,1,3,25,15,8,20,13,27,9,14,19},{28,7,11,26,21,12,17,1,29,24,15,2,5,13,16,10,14,6,25,23,27,4,22,19,9,18,3,20,0,8},{28,7,26,11,12,21,10,22,3,5,23,8,24,0,27,17,18,19,20,15,16,9,1,6,4,14,29,25,13,2},{28,7,26,11,21,12,5,15,27,10,1,19,17,14,3,24,13,8,9,22,29,20,23,2,25,0,16,4,18,6},{29,8,9,24,13,22,25,21,17,15,23,7,11,19,27,3,4,0,2,5,1,26,16,6,18,14,28,10,12,20},{29,8,9,24,22,13,15,5,27,25,16,0,3,14,17,11,12,7,26,21,28,2,23,20,10,19,1,18,4,6},{29,8,24,9,13,22,11,23,1,3,21,6,25,4,28,15,19,20,18,16,17,10,5,7,2,12,27,26,14,0},{29,8,24,9,22,13,3,16,28,11,5,20,15,12,1,25,14,6,10,23,27,18,21,0,26,4,17,2,19,7}}; 
// Applicable when mustNative is an EXHAUSTIVE choice of all genuine failures, and these are genuine 3-slot circuits. For each fixed actual source slot l, support of the contracted native scalar stress consists exactly of the genuine triangle rows whose rank-2 span omits l. Any such support must be cyclic for the exact 30 native stress columns. This test does not assume an allowed-but-unmarked source circuit is positive unless the caller truly enumerated the exact status.
vector<M> fullShortFamilies;unordered_map<unsigned,vector<unsigned>> sfcNear[6];vector<unsigned>sfcAll[6];long long sfcFails=0,sfcTrim=0;bool strictAss=true;
bool physicalCyclic(unsigned s){unsigned v=JSa[s&32767]|JSb[s>>15],a=v&32767,b=v>>15;return ((a&b)|JSco[a|b])==(a|b);}
void sfcStart(){for(int k=2;k<=5;k++)for(unsigned s=(1u<<k)-1;s<(1u<<30);){if(physicalCyclic(s)){sfcAll[k].push_back(s);for(unsigned v=s;v;v=(v-1)&s)if(__builtin_popcount(v)>=1)sfcNear[k][v].push_back(s);}unsigned b=s&-s,x=s+b;s=x|(((x^s)>>2)/b);}assert(sfcAll[2].size()==15&&sfcAll[4].size()==1065);cerr<<"physical scalar cyclic cardinalities";for(int k=2;k<=5;k++)cerr<<" "<<sfcAll[k].size();cerr<<endl;}
void sfcPrep(){assert(sz(mustNative)>=11&&(mustNative&~shortmask)==0);set<M>Q;for(M s=mustNative;s;s&=s-1){int i=__builtin_ctzll(s);assert(sz(c[i])==3);}for(int l=0;l<11;l++){M f=0;for(M s=mustNative;s;s&=s-1){int i=__builtin_ctzll(s);if(!(carrier[i]&(1<<l)))f|=bit(i);}if(f&&sz(f)<=9)Q.insert(f);}fullShortFamilies=vector<M>(Q.begin(),Q.end());sort(fullShortFamilies.begin(),fullShortFamilies.end(),[](M a,M b){return sz(a)!=sz(b)?sz(a)<sz(b):a<b;});sfcFails=sfcTrim=0;}
bool sfcCheck(M used,M pending){unsigned ass=((1u<<30)-1)^unsigned(pending);
 for(M Q:fullShortFamilies){int k=sz(Q),m=sz(Q&~used);if(k==1){sfcFails++;return false;}if(k>=6&&m>2||k==5&&m>3||k==4&&m>3||k==3&&m>2)continue;int J[9],nj=0;unsigned pin=0;for(M va=Q;va;va&=va-1){int j=__builtin_ctzll(va);if(used&bit(j)){int t=srcImage[j];assert(t>=0);pin|=1u<<t;}else J[nj++]=j;}assert(m==nj);
 if(!m){if(!physicalCyclic(pin)){sfcFails++;return false;}continue;}
 unsigned D[9]{},able[9]{},pick[9]{},inall=(1u<<30)-1;long long allCost=1;for(int i=0;i<m;i++){for(M v=pending;v;v&=v-1){int t=__builtin_ctzll(v);if(domAll[t]&bit(J[i]))D[i]|=1u<<t;}if(!D[i]){sfcFails++;return false;}allCost*=__builtin_popcount(D[i]);}
 bool yes=false;auto one=[&](auto&&me,int i,unsigned t,unsigned pos,bool test)->void{if(i==m){if(test&&!physicalCyclic(pin|t))return;yes=true;inall&=(pin|t);for(int s=0;s<m;s++)able[s]|=pick[s];return;}for(unsigned v=D[i]&~t&pos;v;v&=v-1){pick[i]=v&-v;me(me,i+1,t|pick[i],pos,test);}};
 if(k>=6||allCost<65){if(allCost>1100)continue;one(one,0,0,(1u<<30)-1,true);}
 else{vector<unsigned>*list=nullptr;if(!pin)list=&sfcAll[k];else{auto t=sfcNear[k].find(pin);if(t!=sfcNear[k].end())list=&t->second;}if(list&&list->size()>450)continue;if(list)for(unsigned v:*list)if((v&ass)==pin)one(one,0,0,v^pin,false);}
 if(!yes){sfcFails++;return false;}for(M v=pending;v;v&=v-1){int t=__builtin_ctzll(v);M old=domAll[t];if(inall&(1u<<t))domAll[t]&=Q;for(int i=0;i<m;i++)if(!(able[i]&(1u<<t)))domAll[t]&=~bit(J[i]);if(!domAll[t]){sfcFails++;return false;}sfcTrim+=sz(old^domAll[t]);}
 }return true;}

// New at true 11+: virtual intersection x=n_i x n_j. For each other real failed triangle l, choose independent source rays a,b in its carrier. On projective space, n_l(x) is nonzero exactly when n_i(a)n_j(b)-n_i(b)n_j(a) is nonzero. Data give signs, so if the products have contrary signs or one alone is zero this is CERTAINLY nonzero; if both are zero it is CERTAINLY zero. Use all usable a,b; a marked UNKNOWN remains optional, never positive by default.
vector<pair<M,M>> signedV;long long svRej=0,svTrim=0;bool svBad;
void svPrep(){set<pair<M,M>>t;svBad=false;svRej=svTrim=0;auto val=[&](int i,int k){return (carrier[i]>>k&1)?0:(signedSide[i]>>k&1)?1:-1;};for(M ii=mustNative;ii;ii&=ii-1){int i=__builtin_ctzll(ii);for(M jj=ii&(ii-1);jj;jj&=jj-1){int j=__builtin_ctzll(jj);if(carrier[i]==carrier[j])continue;M zero=0,forced=0;for(M tt=mustNative;tt;tt&=tt-1){int k=__builtin_ctzll(tt);bool same=false,diff=false;for(int va=carrier[k];va;va&=va-1){int a=__builtin_ctz(va);for(int vb=va&(va-1);vb;vb&=vb-1){int b=__builtin_ctz(vb);if((JSsp[1<<a]&(1<<b))!=0)continue;int p=val(i,a)*val(j,b),q=val(i,b)*val(j,a);if(!p&&!q)same=true;else if(p*q<=0)diff=true;}}if(same&&diff)svBad=true;if(same)zero|=bit(k);if(diff)forced|=bit(k);}if(forced)t.insert({mustNative^zero,forced});}}
 signedV=vector<pair<M,M>>(t.begin(),t.end());sort(signedV.begin(),signedV.end(),[](auto a,auto b){return sz(a.first)!=sz(b.first)?sz(a.first)<sz(b.first):sz(a.second)>sz(b.second);});}
bool svCheck(M used,M pending){if(svBad)return false;unsigned dp[16]{};for(M v=mustNative;v;v&=v-1){int j=__builtin_ctzll(v);assert(j<16);if(used&bit(j))dp[j]=1u<<srcImage[j];else for(M q=pending;q;q&=q-1){int s=__builtin_ctzll(q);if(domAll[s]&bit(j))dp[j]|=1u<<s;}}
 for(auto[potential,required]:signedV){unsigned v=0;for(M q=potential;q;q&=q-1)v|=dp[__builtin_ctzll(q)];unsigned bad=v^JSallowed(v);if(!bad)continue;for(M m=required;m;m&=m-1){int j=__builtin_ctzll(m);if(!(dp[j]&~bad)){svRej++;return false;}if(!(used&bit(j))){unsigned x=dp[j]&bad;for(;x;x&=x-1){int s=__builtin_ctz(x);domAll[s]&=~bit(j);if(!domAll[s]){svRej++;return false;}svTrim++;}dp[j]&=~bad;}}}return true;}

// When vectors R_s are nonzero covectors on source carrier planes, all marks on the same carrier H are R_s=alpha_s n_H, for ONE chosen oriented normal n_H. The K6 node/cut conservation is a real vector identity. At any cut, if every possibly crossing mark outside H lies in a common dual plane not containing n_H, contract by its annihilator: the real coefficients of signed-crossing H-marks must sum to zero. For assigned crossing signs, this is a primitive integer equation in the SAME unrestricted but nonzero alpha_s on H across all cuts. Distinct alpha signs are NOT prescribed. All separation and positions needed here are certain, so unknown positions merely weaken the bound.
struct ACgroup{M own;vector<M>sep;vector<int>ord;};vector<ACgroup>ACg;unsigned fromcut[31],tocut[31];long long acCheck=0,acReject=0,acPair=0,acGeneral=0,acEqChecks=0;bool sampleAC=false;
void acSetup(){acCheck=acReject=acPair=acGeneral=acEqChecks=0;sampleAC=false;int E0[30][2]={{3,0},{0,3},{2,4},{4,2},{1,5},{5,1},{3,1},{1,2},{2,3},{1,0},{2,5},{3,4},{5,0},{4,5},{0,4},{3,5},{1,4},{2,0},{5,3},{4,1},{0,2},{0,5},{5,4},{4,0},{0,1},{5,2},{4,3},{1,3},{2,1},{3,2}};for(int cut=1;cut<32;cut++){unsigned f=0,t=0;for(int j=0;j<30;j++){int u=(cut>>E0[j][0])&1,v=(cut>>E0[j][1])&1;if(u>v)f|=1u<<j;if(v>u)t|=1u<<j;}fromcut[cut-1]=f;tocut[cut-1]=t;}
 map<int,M>maps;for(M v=mustNative;v;v&=v-1){int j=__builtin_ctzll(v);maps[carrier[j]]|=bit(j);}ACg.clear();for(auto [c0,gr]:maps){// Rank 1 groups are also useful for per-cut contradiction, but existing sign/cycle code covers many of these cheaply.
 ACgroup g;g.own=gr;set<M>sets{0};for(auto[c1,g1]:maps)if(c1!=c0)sets.insert(g1);for(auto[pos,req]:signedV)if(req&gr)sets.insert(mustNative^pos);
 for(M s:sets){bool mx=true;for(M v:sets)if(s!=v&&(s&~v)==0){mx=false;break;}if(mx)g.sep.push_back(s);}for(M v=gr;v;v&=v-1)g.ord.push_back(__builtin_ctzll(v));ACg.push_back(g);}}
constexpr int acP=1000003;int acPow(int a,int t){int v=1;for(;t;t>>=1,a=1ll*a*a%acP)if(t&1)v=1ll*v*a%acP;return v;}
bool acValid(vector<pair<M,M>>&eq,const ACgroup&g){int n=g.ord.size();if(!eq.size())return true;
 if(n==1){acReject++;return false;}if(n==2){int req=0;for(auto[b,p]:eq){if(sz(b)==1){acReject++;return false;}int v=sz(p)==1?1:-1;if(req&&req!=v){acReject++;acPair++;return false;}req=v;}return true;}
 // Integer rank is exactly its modular rank: all row entries are {-1,0,1}, group size<=8 (source supports on a single carrier), so every minor <=8^4=4096. Append e_j unchanged. A unit row in the exact rowspace forces alpha_j=0.
 assert(n<=8);int basis[8][8]{},nb=0;for(auto[b,p]:eq){if(sz(b)==1){acReject++;return false;}int a[8]{};for(int i=0;i<n;i++)if(b&bit(g.ord[i]))a[i]=p&bit(g.ord[i])?1:acP-1;
 for(int k=0;k<n;k++)if(a[k]){if(!basis[k][k]){int z=acPow(a[k],acP-2);for(int l=k;l<n;l++)basis[k][l]=1ll*a[l]*z%acP;nb++;break;}int z=a[k];for(int l=k;l<n;l++)a[l]=(a[l]+acP-(1ll*basis[k][l]*z%acP))%acP;}}
 if(nb==n){acReject++;acGeneral++;return false;}for(int k=n-1;k>=0;k--)if(basis[k][k])for(int l=k+1;l<n;l++)if(basis[k][l]&&basis[l][l]){int z=basis[k][l];for(int t=l;t<n;t++)basis[k][t]=(basis[k][t]+acP-(1ll*basis[l][t]*z%acP))%acP;}
 for(int j=0;j<n;j++)if(basis[j][j]){bool unit=true;for(int i=j+1;i<n;i++)if(basis[j][i])unit=false;if(unit){acReject++;acGeneral++;return false;}}return true;}
bool acTest(M used,M pending){if(sz(used&mustNative)<3)return true;unsigned dp[16]{};for(M v=mustNative;v;v&=v-1){int j=__builtin_ctzll(v);if(used&bit(j))dp[j]=1u<<srcImage[j];else for(M q=pending;q;q&=q-1){int i=__builtin_ctzll(q);if(domAll[i]&bit(j))dp[j]|=1u<<i;}}
 M can[31]{},fixed[31]{},plus[31]{};bool eligible=false;for(int c=0;c<31;c++){unsigned f=fromcut[c],t=tocut[c],z=(1u<<30)-1u-(f|t);for(M v=mustNative;v;v&=v-1){int j=__builtin_ctzll(v);unsigned d=dp[j];if(!d)return false;int a=!!(d&f),b=!!(d&t),w=!!(d&z);if(a||b)can[c]|=bit(j);if(a+b+w==1){fixed[c]|=bit(j);if(a)plus[c]|=bit(j);}}eligible|=!!(can[c]&fixed[c]);}
 if(!eligible)return true;acCheck++;for(auto&g:ACg){vector<pair<M,M>>eq;for(int c=0;c<31;c++){M m=g.own&can[c];if(!m||(m&~fixed[c]))continue;M rest=can[c]&~g.own;bool yes=false;for(M z:g.sep)if(!(rest&~z)){yes=true;break;}if(!yes)continue;M p=m&plus[c];if(p>(m^p))p=m^p;eq.emplace_back(m,p);}
 if(eq.empty())continue;sort(eq.begin(),eq.end());eq.erase(unique(eq.begin(),eq.end()),eq.end());acEqChecks+=eq.size();if(!acValid(eq,g)){if(!sampleAC){sampleAC=true;cerr<<"K6 cut real co-amplitude FAIL "<<typeNow<<" carrierMask "<<g.own<<" equations ";for(auto[b,p]:eq)cerr<<b<<":"<<p<<",";cerr<<" real labels ";for(M v=used&mustNative;v;v&=v-1){int j=__builtin_ctzll(v);cerr<<j<<":"<<srcImage[j]<<",";}cerr<<endl;}return false;}}return true;}

bool rec(M used,M pending){if(!gtest(used))return false;
 if(++nodes>limit0){timeout0=true;return false;}if(!pending)return acTest(used,pending);int target=-1;M d=0,uni=0;int best=1000;
 for(M t0=pending;t0;t0&=t0-1){int t=__builtin_ctzll(t0);M av=domain(t,used);domAll[t]=av;if(!av)return false;uni|=av;int k=sz(av);if(k<=best){best=k;d=av;target=t;}}
 if(!svCheck(used,pending)||!sfcCheck(used,pending)||!acTest(used,pending))return false;best=1000;uni=0;for(M tt=pending;tt;tt&=tt-1){int v=__builtin_ctzll(tt);uni|=domAll[v];if(sz(domAll[v])<=best){best=sz(domAll[v]);d=domAll[v];target=v;}}if(sz(uni)<sz(pending))return false;if(tenOn&&(!checkTen(used)||!exactHall(pending)))return false;
 vector<pair<int,int>> choices;int forced=-1;M fc=0;int win=10000,value=0;
 for(M z=mustNative&~used;z;z&=z-1){int s=__builtin_ctzll(z);M av=0;for(M u=pending;u;u&=u-1){int t=__builtin_ctzll(u);if(domAll[t]&bit(s))av|=bit(t);}if(!av)return false;int qual=0;for(M x=used;x;x&=x-1){int v=__builtin_ctzll(x);for(int k:sl[s][v])qual+=outT[k]?8:1;}if(sz(av)<win||(sz(av)==win&&qual>=value)){win=sz(av);fc=av;forced=s;value=qual;}}
 if(forced>=0&&(win<=best+2||sz(used)<=3)){M take=fc;for(M z=fc;z;z&=z-1){int t=__builtin_ctzll(z);for(auto &g:Tgroup){bool fix=1;for(M u=(bit(n)-1)^pending;u;u&=u-1){int w=__builtin_ctzll(u);if(g[w]!=w){fix=0;break;}}if(fix&&g[t]>t&&(fc&bit(g[t]))){take^=bit(t);break;}}}for(M u=take;u;u&=u-1)choices.push_back({__builtin_ctzll(u),forced});}
 else { // Simple Hall necessary condition on vertex domains for every clique of two/three identical-size domains.
 if(reduce0&&sz(d)>1){
  for(const auto &p:gens){
   bool fixes=true;for(M u=used;u;u&=u-1){int i=__builtin_ctzll(u);if(p[i]!=i){fixes=false;break;}}
   if(!fixes)continue;for(M u=(all^unused);u;u&=u-1){int i=__builtin_ctzll(u);if(unused&bit(p[i])){fixes=false;break;}}
   if(!fixes)continue;
   for(M v=d;v;v&=v-1){int i=__builtin_ctzll(v);int j=p[i];if(j<i&&(d&bit(j)))d^=bit(i);}
  }
 }
 for(M z=d;z;z&=z-1)choices.push_back({target,__builtin_ctzll(z)});}
 int lsave[386],psave[386];if(concur){copy(gl,gl+386,lsave);copy(gp,gp+386,psave);}int save[100];int saveU[100];M saveFib[64];if(fiberOn){copy(un,un+F,saveU);copy(facImg,facImg+N,saveFib);}M saveAllow[64];if(geom0)copy(allowed,allowed+N,saveAllow);for(auto turn:choices){target=turn.first;int s=turn.second;chosen[target]=s;srcImage[s]=target;
  for(int f:inc[target]){save[f]=un[f];un[f]|=c[s];byF[f]|=bit(s);}
  if(geom0){for(int i=0;i<n;i++)if(i!=target&&chosen[i]>=0)for(int j=0;j<i;j++)if(j!=target&&chosen[j]>=0){int u=c[s]|c[chosen[i]]|c[chosen[j]];M pl=geo[target][i][j];for(M k=nearby[u]&~used&~bit(s);k;k&=k-1)allowed[__builtin_ctzll(k)]&=pl;
 if(doCyclic){auto parts=dPart[s][chosen[i]][chosen[j]];M maps[3]={diagTarget[target][i][j],diagTarget[target][j][i],diagTarget[i][j][target]};for(int z=0;z<3;z++)for(M k=parts[z]&~used&~bit(s);k;k&=k-1){M &x=allowed[__builtin_ctzll(k)];if(x&~maps[z])ncyc++;x&=maps[z];}}}}
  bool ok=true;if(fiberOn)ok=fiberClose(s,target,used|bit(s),saveU);if(concur&&ok){for(int i=0;i<n&&ok;i++)if(i!=target&&chosen[i]>=0){int e=chordix[i][target];for(int T:sl[s][chosen[i]])if(!putline(T,e)){ok=false;break;}}}
  if(ok&&arOn)ok=arTest(s);if(ok&&sixOn)ok=appliesSix(s,used|bit(s));int qh=histQ.size(),qe=evQ.size();if(ok&&qtOn)ok=addCellQ(target);if(ok&&rec(used|bit(s),pending^bit(target)))return true;if(qtOn)rewindQ(qh,qe);
  for(int f:inc[target]){un[f]=save[f];byF[f]^=bit(s);}
  if(fiberOn){copy(saveU,saveU+F,un);copy(saveFib,saveFib+N,facImg);}if(concur){copy(lsave,lsave+386,gl);copy(psave,psave+386,gp);}if(geom0)copy(saveAllow,saveAllow+N,allowed);chosen[target]=-1;srcImage[s]=-1;if(timeout0)return false;
 }
 return false;
}
int main(int argc,char**argv){gread();limit0=argc>1?stoll(argv[1]):100000;cin>>n>>F;for(int i=0;i<F;i++){cin>>tar[i];tarSz[i]=sz(tar[i]);for(int t=0;t<n;t++)if((member[t][i]=(tar[i]>>t)&1))inc[t].push_back(i);}int nq;cin>>nq;while(nq--){int q[4];for(auto &v:q)cin>>v;sort(q,q+4);do{geo[q[0]][q[1]][q[2]]|=bit(q[3]);}while(next_permutation(q,q+4));}geom0=argc<3||atoi(argv[2]);concur=argc>2&&atoi(argv[2])>=2;doCyclic=argc>2&&atoi(argv[2])>=3;
 if(concur){ifstream fi(string("/tmp/ico_chords")+to_string(n)+".dat");int p,k,m;fi>>p>>k>>m;assert(p==n&&k==n*(n-1)/2);int t=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)chordix[i][j]=chordix[j][i]=t++;while(m--){int a,b,x;fi>>a>>b>>x;cx[a][b]=cx[b][a]=x;}assert(fi);if(doCyclic){
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++)if(i!=j&&i!=k&&j!=k)for(int h=0;h<n;h++)if(i!=h&&j!=h&&k!=h&&cx[chordix[i][j]][chordix[k][h]]>0)diagTarget[i][j][k]|=bit(h);
 }}
 qtOn=argc>2&&atoi(argv[2])>=4;jointOn=argc>2&&atoi(argv[2])>=5;if(qtOn)readQ();sixOn=argc>2&&atoi(argv[2])>=6;if(sixOn)readsix();fiberOn=argc>2&&atoi(argv[2])>=8;tenOn=(n==30||n==32)&&argc>2&&atoi(argv[2])>=9;if(tenOn)readTen();arCod=3;arOn=argc>2&&atoi(argv[2])>=10;if(arOn)arRead();sfcStart();int nt;cin>>nt;
 for(int m=0;m<nt;m++){string id;int gs;cin>>id>>N;typeNow=id;fiberEmpty=fiberCap=fiberAdded=0;for(int i=0;i<N;i++)cin>>c[i];cin>>gs;gens.assign(gs,vector<int>(N));for(auto&p:gens)for(int&i:p)cin>>i;int nR;cin>>nR;vector<pair<int,int>> RP(nR);for(auto&[i,j]:RP)cin>>i>>j;int groups[11],ranks[1024];for(int &i:groups)cin>>i;for(int&i:ranks)cin>>i;all=N==64?~M(0):bit(N)-1;dif=N-n;for(int a=0;a<11;a++)father0[a]=a;
 shortmask=0;gfail=gpriv=shortfail=0;for(int s=0;s<N;s++){int base=0;for(int k=c[s];k;k&=k-1){int l=__builtin_ctz(k);if(groups[l]>=0)base|=1<<groups[l];}carrier[s]=0;for(int l=0;l<11;l++)if(groups[l]<0||ranks[base|(1<<groups[l])]==ranks[base])carrier[s]|=1<<l;if(sz(c[s])<4)shortmask|=bit(s);}virtualInit();int nonzero=2047;for(int i=0;i<N;i++){if(sz(c[i])==1)nonzero^=c[i];if(sz(c[i])==2){int a=__builtin_ctz(c[i]),b=__builtin_ctz(c[i]^(1<<a));father0[rootx(a)]=rootx(b);}}
 int rank0[2048];for(int k=0;k<2048;k++){M v=0;for(int j=0;j<N;j++)if((c[j]&k)==c[j])v|=bit(j);in[k]=v;int mask=0;for(int j=0;j<11;j++)if((k>>j&1)&&groups[j]>=0)mask|=1<<groups[j];rank0[k]=ranks[mask];}
 for(int k=0;k<2048;k++){M h=0;if(sz(k)<=6)for(int l=0;l<N;l++){int j=k|c[l];if(sz(j)<=3+rank0[j])h|=bit(l);}nearby[k]=h;}
  for(int t=0;t<2048;t++){JSsp[t]=0;for(int j=0;j<11;j++)if(rank0[t]==rank0[t|1<<j])JSsp[t]|=1<<j;}JSadd=JSreject=0; if(arOn)arSetup();if(sixOn)setsix();nd4=ncyc=0;
 if(doCyclic){for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++)fill(dPart[i][j][k],dPart[i][j][k]+3,0);
 for(int u=0;u<2048;u++)if(sz(u)<=6&&sz(in[u])>=4){M K=in[u];int v=0;for(M x=K;x;x&=x-1)v|=c[__builtin_ctzll(x)];if(v!=u||sz(u)-rank0[u]-1!=2)continue;
 vector<int>cycle;int first=__builtin_ctzll(K),last=-1,p=first;while(true){cycle.push_back(p);int nn=0,next=-1;for(M x=K&~bit(p);x;x&=x-1){int j=__builtin_ctzll(x),v=c[p]|c[j];if(sz(v)-rank0[v]-1==1){nn++;if(j!=last)next=j;}}
 assert(nn==2&&next>=0);last=p;p=next;if(p==first)break;assert(cycle.size()<sz(K));}assert(cycle.size()==sz(K));
 int m=cycle.size();for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)for(int g=b+1;g<m;g++)for(int d=g+1;d<m;d++){
 int x[4]={cycle[a],cycle[b],cycle[g],cycle[d]},ord[4]={0,1,2,3};nd4++;do{int t=(ord[0]+2)%4;int z=ord[1]==t?0:ord[2]==t?1:2;dPart[x[ord[0]]][x[ord[1]]][x[ord[2]]][z]|=bit(x[ord[3]]);}while(next_permutation(ord,ord+4));}
 }}
  if(concur){
   int numT=0,maskT[330];fill(outT,outT+386,false);for(int t=0;t<2048;t++)if(sz(t)==4&&rank0[t]==3){maskT[numT]=t;inT[numT]=(in[t]!=0);outT[numT]=!inT[numT];numT++;}
   for(int a=0;a<N;a++)for(int b=0;b<N;b++)sl[a][b].clear();
   for(int q=0;q<2048;q++)if(sz(q)==5&&rank0[q]==3&&sz(in[q])>=2)for(M z=in[q];z;z&=z-1){int i=__builtin_ctzll(z);for(M h=z&(z-1);h;h&=h-1){int j=__builtin_ctzll(h);for(int t=0;t<numT;t++)if((maskT[t]&q)==maskT[t]){sl[i][j].push_back(t);sl[j][i].push_back(t);}}}
   for(auto [i,j]:RP){vector<pair<int,int>> pp;int m=(1<<i)|(1<<j),pi=numT++;assert(pi<386);inT[pi]=false;outT[pi]=true;for(int a=0;a<N;a++)if((c[a]&m)==(1<<i))for(int b=0;b<N;b++)if((c[a]^m)==c[b]){sl[a][b].push_back(pi);sl[b][a].push_back(pi);pp.push_back({a,b});}
    if(doCyclic)for(int h=0;h<pp.size();h++)for(int t=0;t<h;t++){
     int x[4]={pp[h].first,pp[t].first,pp[t].second,pp[h].second},ord[4]={0,1,2,3};do{int z=(ord[0]+2)%4;int u=ord[1]==z?0:ord[2]==z?1:2;dPart[x[ord[0]]][x[ord[1]]][x[ord[2]]][u]|=bit(x[ord[3]]);}while(next_permutation(ord,ord+4));}
   }
   for(int i=0;i<N;i++)for(int j=0;j<N;j++){auto&h=sl[i][j];sort(h.begin(),h.end());h.erase(unique(h.begin(),h.end()),h.end());}
  }
  vector<int>orbMin(N);for(int i=0;i<N;i++){M orb=bit(i),prev;do{prev=orb;for(M z=orb;z;z&=z-1){int h=__builtin_ctzll(z);for(auto &g:gens)orb|=bit(g[h]);}}while(orb!=prev);orbMin[i]=__builtin_ctzll(orb);}
 fill(cWith,cWith+11,0);for(int j=0;j<N;j++)for(int k=0;k<11;k++)if(c[j]>>k&1)cWith[k]|=bit(j);tenRef=hallRef=0;
  for(int md=0;md<1;md++){badPair=badJoint=badJointStrict=0;prunedCone=prunedMeet=0;bool yes=false;timeout0=false;nodes=0;int bound0=0;
   map<int,vector<int>> byPlane;for(M z=shortmask;z;z&=z-1){int s=__builtin_ctzll(z);byPlane[carrier[s]].push_back(s);}mustNative=stoull(id.substr(id.find_last_of('_')+1));assert((mustNative&~shortmask)==0&&sz(mustNative)>=1);reduce0=false;
 for(int j=0;j<N;j++){int sign;cin>>sign;if(!(mustNative&bit(j)))continue;assert(sign>0&&sign!=2047&&!(sign&carrier[j]));signedSide[j]=sign;}
 assert(mustNative);sfcPrep();svPrep();acSetup();int anc=__builtin_ctzll(mustNative);int sc=-1;for(M z=mustNative;z;z&=z-1){int s=__builtin_ctzll(z),q=0;for(M y=mustNative;y;y&=y-1){int ss=__builtin_ctzll(y);for(int k:sl[s][ss])q+=outT[k]?16:1;}if(q>=sc){anc=s;sc=q;}}for(int a=anc;a==anc&&!yes&&!timeout0;a++){unused=all;dif=N-n;for(int t0=0;t0<(n==32?2:1)&&!yes&&!timeout0;t0++){t0=29;fill(un,un+F,0);fill(byF,byF+F,0);fill(chosen,chosen+n,-1);
     fill(gl,gl+386,-1);fill(gp,gp+386,-1);fill(allowed,allowed+N,bit(n)-1);chosen[t0]=a;fill(srcImage,srcImage+64,-1);srcImage[a]=t0;for(int f:inc[t0]){un[f]=c[a];byF[f]=bit(a);}
     // lower-index slots are forced omitted. in[...] still contains them, so exact effective budgets in this implementation count all surplus, not reduced a.
     dif=N-n;bool initOK=true;if(qtOn){initQ();initOK=addCellQ(t0);}if(fiberOn){fill(facImg,facImg+N,bit(n)-1);int zz[100]={};if(initOK)initOK=fiberClose(a,t0,bit(a),zz);}if(initOK)yes=rec(bit(a),(bit(n)-1)^bit(t0));}
    dif=N-n;
   }
   cout<<id<<" n,circuits "<<n<<" "<<N<<" virtual-contraction-rejections "<<virtFail<<" virtual-contraction-deletions "<<virtDel<<" joint-stress-rejections "<<JSreject<<" joint-stress-add "<<JSadd<<" gamma-rejections "<<gfail<<" gamma-private "<<gpriv<<" deficit-nine "<<shortfail<<" branches "<<nodes<<" projective-rejections "<<prunedMeet<<" inadmissible-intersections "<<prunedCone<<" cyclic-quads "<<nd4<<" cyclic-mask-trims "<<ncyc<<" strict-private-pairs "<<badPair<<" joint-quota "<<badJoint<<" subunit-sum "<<badJointStrict<<" six-cycles "<<sixNum<<" six-mask-trims "<<sixTrim<<" six-rejections "<<sixReject<<" "<<"k6-checked "<<acCheck<<" k6-equations "<<acEqChecks<<" k6-rejected "<<acReject<<" k6-conflicting-amplitudes "<<acPair<<" k6-common-rank "<<acGeneral<<" signed-virtual-fail "<<svRej<<" signed-virtual-trim "<<svTrim<<" scalar-kernel-fails "<<sfcFails<<" scalar-centre-domain-trim "<<sfcTrim<<" fiber-empty "<<fiberEmpty<<" fiber-cap "<<fiberCap<<" virtual-additions "<<fiberAdded<<" minors "<<tenRef<<" hall "<<hallRef<<" joint-cycle-checks "<<arChecks<<" joint-cycle-rejections "<<arFail<<" "<<(timeout0?"OPEN":yes?"FOUND":"NONE")<<endl;if(yes){cout<<"assignment "<<id;for(int i=0;i<n;i++)cout<<" "<<c[chosen[i]];cout<<endl;}
  }
 }
}
