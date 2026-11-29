/* Necessary face-subset recognition with surplus dictionary elements. No genericity assumptions in this face-only test.
 C++ finite backtracking, label subsets are actual circuits, global H acts solely on target labels.
 Input (n,#faces,face masks, #types, per-type circuit masks and verified swap permutations). */
#include <bits/stdc++.h>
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

#include "eight_cone_witsample.hpp"
bool rec(M used,M pending){if(!gtest(used))return false;
 if(++nodes>limit0){timeout0=true;return false;}if(!pending)return true;int target=-1;M d=0,uni=0;int best=1000;
 for(M t0=pending;t0;t0&=t0-1){int t=__builtin_ctzll(t0);M av=domain(t,used);domAll[t]=av;if(!av)return false;uni|=av;int k=sz(av);if(k<best){best=k;d=av;target=t;}}
 if(sz(uni)<sz(pending))return false;if(tenOn&&(!checkTen(used)||!exactHall(pending)))return false;
 // Simple Hall necessary condition on vertex domains for every clique of two/three identical-size domains.
 if(reduce0&&sz(d)>1){
  for(const auto &p:gens){
   bool fixes=true;for(M u=used;u;u&=u-1){int i=__builtin_ctzll(u);if(p[i]!=i){fixes=false;break;}}
   if(!fixes)continue;for(M u=(all^unused);u;u&=u-1){int i=__builtin_ctzll(u);if(unused&bit(p[i])){fixes=false;break;}}
   if(!fixes)continue;
   for(M v=d;v;v&=v-1){int i=__builtin_ctzll(v);int j=p[i];if(j<i&&(d&bit(j)))d^=bit(i);}
  }
 }
 int lsave[386],psave[386];if(concur){copy(gl,gl+386,lsave);copy(gp,gp+386,psave);}int save[100];int saveU[100];M saveFib[64];if(fiberOn){copy(un,un+F,saveU);copy(facImg,facImg+N,saveFib);}M saveAllow[64];if(geom0)copy(allowed,allowed+N,saveAllow);for(M z=d;z;z&=z-1){int s=__builtin_ctzll(z);chosen[target]=s;srcImage[s]=target;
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
int main(int argc,char**argv){gread();physRead();mRead();limit0=argc>1?stoll(argv[1]):100000;cin>>n>>F;for(int i=0;i<F;i++){cin>>tar[i];tarSz[i]=sz(tar[i]);for(int t=0;t<n;t++)if((member[t][i]=(tar[i]>>t)&1))inc[t].push_back(i);}int nq;cin>>nq;while(nq--){int q[4];for(auto &v:q)cin>>v;sort(q,q+4);do{geo[q[0]][q[1]][q[2]]|=bit(q[3]);}while(next_permutation(q,q+4));}geom0=argc<3||atoi(argv[2]);concur=argc>2&&atoi(argv[2])>=2;doCyclic=argc>2&&atoi(argv[2])>=3;
 if(concur){ifstream fi(string("/tmp/ico_chords")+to_string(n)+".dat");int p,k,m;fi>>p>>k>>m;assert(p==n&&k==n*(n-1)/2);int t=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)chordix[i][j]=chordix[j][i]=t++;while(m--){int a,b,x;fi>>a>>b>>x;cx[a][b]=cx[b][a]=x;}assert(fi);if(doCyclic){
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++)if(i!=j&&i!=k&&j!=k)for(int h=0;h<n;h++)if(i!=h&&j!=h&&k!=h&&cx[chordix[i][j]][chordix[k][h]]>0)diagTarget[i][j][k]|=bit(h);
 }}
 qtOn=argc>2&&atoi(argv[2])>=4;jointOn=argc>2&&atoi(argv[2])>=5;if(qtOn)readQ();sixOn=argc>2&&atoi(argv[2])>=6;if(sixOn)readsix();fiberOn=argc>2&&atoi(argv[2])>=8;tenOn=(n==30||n==32)&&argc>2&&atoi(argv[2])>=9;if(tenOn)readTen();arCod=3;arOn=argc>2&&atoi(argv[2])>=10;if(arOn)arRead();int nt;cin>>nt;
 for(int m=0;m<nt;m++){string id;int gs;cin>>id>>N;typeNow=id;fiberEmpty=fiberCap=fiberAdded=0;for(int i=0;i<N;i++)cin>>c[i];cin>>gs;gens.assign(gs,vector<int>(N));for(auto&p:gens)for(int&i:p)cin>>i;int nR;cin>>nR;vector<pair<int,int>> RP(nR);for(auto&[i,j]:RP)cin>>i>>j;int groups[11],ranks[256];for(int &i:groups)cin>>i;for(int&i:ranks)cin>>i;all=N==64?~M(0):bit(N)-1;dif=N-n;for(int a=0;a<11;a++)father0[a]=a;
 shortmask=0;gfail=gpriv=shortfail=0;for(int s=0;s<N;s++){int base=0;for(int k=c[s];k;k&=k-1){int l=__builtin_ctz(k);if(groups[l]>=0)base|=1<<groups[l];}carrier[s]=0;for(int l=0;l<11;l++)if(groups[l]<0||ranks[base|(1<<groups[l])]==ranks[base])carrier[s]|=1<<l;if(sz(c[s])<4)shortmask|=bit(s);}virtualInit();int nonzero=2047;for(int i=0;i<N;i++){if(sz(c[i])==1)nonzero^=c[i];if(sz(c[i])==2){int a=__builtin_ctz(c[i]),b=__builtin_ctz(c[i]^(1<<a));father0[rootx(a)]=rootx(b);}}
 int rank0[2048];for(int k=0;k<2048;k++){M v=0;for(int j=0;j<N;j++)if((c[j]&k)==c[j])v|=bit(j);in[k]=v;int mask=0;for(int j=0;j<11;j++)if((k>>j&1)&&groups[j]>=0)mask|=1<<groups[j];rank0[k]=ranks[mask];}
 for(int k=0;k<2048;k++){M h=0;if(sz(k)<=6)for(int l=0;l<N;l++){int j=k|c[l];if(sz(j)<=3+rank0[j])h|=bit(l);}nearby[k]=h;}
  for(int t=0;t<2048;t++){JSsp[t]=0;for(int j=0;j<11;j++)if(rank0[t]==rank0[t|1<<j])JSsp[t]|=1<<j;}phtested=phkill=phfield=0;monoCyc=monoOne=monoJoint=monoSub=monoScan=0;std::fill(mPrinted,mPrinted+4,false);JSadd=JSreject=0; if(arOn)arSetup();if(sixOn)setsix();nd4=ncyc=0;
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
   for(int a=0;a<=dif&&(!a||sz(c[0])>1)&&!yes&&!timeout0;a++){if(orbMin[a]!=a)continue;unused=all^((bit(a))-1);dif=N-n-a;for(int t0=0;t0<(n==32?2:1)&&!yes&&!timeout0;t0++){fill(un,un+F,0);fill(byF,byF+F,0);fill(chosen,chosen+n,-1);
     fill(gl,gl+386,-1);fill(gp,gp+386,-1);fill(allowed,allowed+N,bit(n)-1);chosen[t0]=a;fill(srcImage,srcImage+64,-1);srcImage[a]=t0;for(int f:inc[t0]){un[f]=c[a];byF[f]=bit(a);}
     // lower-index slots are forced omitted. in[...] still contains them, so exact effective budgets in this implementation count all surplus, not reduced a.
     dif=N-n;bool initOK=true;if(qtOn){initQ();initOK=addCellQ(t0);}if(fiberOn){fill(facImg,facImg+N,bit(n)-1);int zz[100]={};if(initOK)initOK=fiberClose(a,t0,bit(a),zz);}if(initOK)yes=rec(bit(a),(bit(n)-1)^bit(t0));}
    dif=N-n;
   }
   cout<<id<<" n,circuits "<<n<<" "<<N<<" monomial-cycle "<<monoCyc<<" monomial-overunit "<<monoOne<<" monomial-joint "<<monoJoint<<" monomial-joint-subunit "<<monoSub<<" monomial-scans "<<monoScan<<" ten-class-treatments "<<phtested<<" ten-class-cuts "<<phkill<<" strict-exact-class-cuts "<<phfield<<" virtual-contraction-rejections "<<virtFail<<" virtual-contraction-deletions "<<virtDel<<" joint-stress-rejections "<<JSreject<<" joint-stress-add "<<JSadd<<" gamma-rejections "<<gfail<<" gamma-private "<<gpriv<<" deficit-nine "<<shortfail<<" branches "<<nodes<<" projective-rejections "<<prunedMeet<<" inadmissible-intersections "<<prunedCone<<" cyclic-quads "<<nd4<<" cyclic-mask-trims "<<ncyc<<" strict-private-pairs "<<badPair<<" joint-quota "<<badJoint<<" subunit-sum "<<badJointStrict<<" six-cycles "<<sixNum<<" six-mask-trims "<<sixTrim<<" six-rejections "<<sixReject<<" "<<"fiber-empty "<<fiberEmpty<<" fiber-cap "<<fiberCap<<" virtual-additions "<<fiberAdded<<" minors "<<tenRef<<" hall "<<hallRef<<" joint-cycle-checks "<<arChecks<<" joint-cycle-rejections "<<arFail<<" "<<(timeout0?"OPEN":yes?"FOUND":"NONE")<<endl;if(yes){cout<<"assignment "<<id;for(int i=0;i<n;i++)cout<<" "<<c[chosen[i]];cout<<endl;}
  }
 }
}
