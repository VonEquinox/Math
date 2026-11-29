/* Four-node directed graphical quotients, signed repetitions allowed. */
/* Codimension THREE with up to four underlying projective lines in general position. See gale_rankthree_fourlines.py. No 5D concurrency rule is applied. */
/* Necessary face-subset recognition with surplus dictionary elements. No genericity assumptions in this face-only test.
 C++ finite backtracking, label subsets are actual circuits, global H acts solely on target labels.
 Input (n,#faces,face masks, #types, per-type circuit masks and verified swap permutations). */
#include <bits/stdc++.h>
using namespace std;using M=uint64_t;M bit(int i){return 1ull<<i;}int sz(M m){return __builtin_popcountll(m);}
M geo[32][32][32],allowed[64],nearby[2048];bool geom0=true;int father0[11];int rootx(int i){while(father0[i]!=i)i=father0[i];return i;}int n,N,F,Fac[100],tarSz[100],chosen[40],c[64],member[40][100],dif;M tar[100],in[2048],all,unused,byF[100],unperm[64];int un[100];vector<int>inc[40];vector<vector<int>>gens;long long nodes,limit0;bool timeout0,reduce0=true;
// For a true 2-face and four retained circuits, store the unique intersecting closed diagonals.
M diagTarget[32][32][32],dPart[64][64][64][3];bool doCyclic=false;long long nd4=0,ncyc=0;
int chordix[32][32],cx[496][496],gl[165],gp[165];bool inT[165],concur=false;vector<int>sl[64][64];int prunedCone=0,prunedMeet=0;bool putline(int T,int l){if(gl[T]<0){gl[T]=l;return true;}if(gl[T]==l)return true;int x=cx[gl[T]][l];if(!x){prunedMeet++;return false;}if(inT[T]&&x<0){prunedCone++;return false;}x=abs(x);if(gp[T]<0){gp[T]=x;return true;}if(gp[T]!=x){prunedMeet++;return false;}return true;}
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

// All circuits in this four-line quotient are projectively regular.  Their signed source 0/1 columns can be normalized by common positive slot magnitudes.
// Full modular rank excludes any projective mapping of those columns to the assigned target points, without assuming generic target points or a numerical tolerance.
constexpr unsigned MP=65521;struct BasisM{unsigned r[64][64]={};int D=0;vector<int> piv;void init(int d){D=d;memset(r,0,sizeof(r));piv.clear();}void reset(int k){while(piv.size()>k){int i=piv.back();piv.pop_back();r[i][i]=0;}}};unsigned mi[MP],mpoint[32][3];int comp[64][8];BasisM matA,matE;bool modOn=false,modPrint=false;long long modFail=0;
bool addrM(BasisM& B,unsigned*x){for(int i=0;i<B.D;i++)if(x[i]){auto*r=B.r[i];if(r[i]){unsigned m=MP-x[i];for(int j=i+1;j<B.D;j++)x[j]=(x[j]+m*r[j])%MP;x[i]=0;}else{unsigned m=mi[x[i]];for(int j=i;j<B.D;j++)r[j]=(x[j]*m)%MP;B.piv.push_back(i);return true;}}return false;}
void modread(){ifstream f(string("/tmp/ico_modpoints")+to_string(n)+".dat");int s,p,g;f>>s>>p>>g;assert(f&&s==n&&p==MP&&(1ll*g*g-g-1)%MP==0);for(int i=0;i<n;i++)for(int h=0;h<3;h++)f>>mpoint[i][h];assert(f);mi[1]=1;for(unsigned i=2;i<MP;i++)mi[i]=(MP-(MP/i)*mi[MP%i]%MP)%MP;}
void modclass(){BasisM tmp;tmp.init(N);vector<int> slots;for(int i=0;i<11;i++){unsigned x[64]={};for(int e=0;e<N;e++)x[e]=c[e]>>i&1;if(addrM(tmp,x))slots.push_back(i);}assert(slots.size()==8);for(int e=0;e<N;e++)for(int i=0;i<8;i++)comp[e][i]=c[e]>>slots[i]&1;modFail=0;}
bool modadd(int s,int v){unsigned t[64]={};for(int i=0;i<8;i++)t[i]=comp[s][i];addrM(matA,t);for(int h=0;h<3;h++){unsigned x[64]={},p=mpoint[v][h]?MP-mpoint[v][h]:0;for(int i=0;i<8;i++)if(comp[s][i]){x[8*h+i]=1;x[24+i]=p;}addrM(matE,x);}if(matE.piv.size()==4*matA.piv.size()){modFail++;if(!modPrint){cerr<<"modular impossibility d "<<matA.piv.size()<<" E rank "<<matE.piv.size()<<" instance "<<typeNow<<" assignment ";for(int j=0;j<n;j++)if(chosen[j]>=0)cerr<<j<<":"<<c[chosen[j]]<<",";cerr<<endl;modPrint=true;}return false;}return true;}

// Omitted circuits are not unconstrained dummies: every one has some image in the target and must respect all pulled-back faces simultaneously.
bool fiberOn=false;M facImg[64];unordered_map<M,vector<int>>fSuper;long long fiberEmpty=0,fiberCap=0,fiberAdded=0;string fiberName;bool fiberPrinted=false;
const vector<int>& superImg(M z){auto it=fSuper.find(z);if(it!=fSuper.end())return it->second;vector<int>q;for(int f=0;f<F;f++)if((z&~tar[f])==0)q.push_back(f);return fSuper.emplace(z,move(q)).first->second;}
bool fiberClose(int s,int t,M used,const int*oldU){
 int cq[512],len=0,top=0;bool inQ[64]={};auto push=[&](int h){if(!inQ[h]){inQ[h]=true;cq[len++]=h;assert(len<511);}};
 auto adjust=[&](int f,int from,int to){if(from==to)return true;M a=in[to],b=in[from];if(sz(a)>tarSz[f]+dif||(a&used&~byF[f])){fiberCap++;return false;}for(M v=a&~b;v;v&=v-1){int h=__builtin_ctzll(v);M z=facImg[h]&tar[f];if(!z){fiberEmpty++;if(!fiberPrinted&&srcImage[h]<0){cerr<<"omitted true circuit impossible c="<<c[h]<<" previous image mask "<<facImg[h]<<" newly forced face "<<tar[f]<<" instance "<<typeNow<<" assignment ";for(int j=0;j<n;j++)if(chosen[j]>=0)cerr<<j<<":"<<c[chosen[j]]<<",";cerr<<endl;fiberPrinted=true;}return false;}if(z!=facImg[h]){facImg[h]=z;push(h);}}return true;};
 if(!(facImg[s]&bit(t)))return false;if(facImg[s]!=bit(t)){facImg[s]=bit(t);push(s);}for(int f:inc[t])if(!adjust(f,oldU[f],un[f]))return false;
 while(top<len){int h=cq[top++];inQ[h]=false;M z=facImg[h];assert(z);for(int f:superImg(z)){int old=un[f];int v=old|c[h];if(old!=v){un[f]=v;fiberAdded++;if(!adjust(f,old,v))return false;}}}
 for(int h=0;h<N;h++)allowed[h]&=facImg[h];return true;}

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
bool rec(M used,M pending){
 if(++nodes>limit0){timeout0=true;return false;}if(!pending)return true;int target=-1;M d=0,uni=0;int best=1000;
 for(M t0=pending;t0;t0&=t0-1){int t=__builtin_ctzll(t0);M av=domain(t,used);if(!av)return false;uni|=av;int k=sz(av);if(k<best){best=k;d=av;target=t;}}
 if(sz(uni)<sz(pending))return false;
 // Simple Hall necessary condition on vertex domains for every clique of two/three identical-size domains.
 if(reduce0&&sz(d)>1){
  for(const auto &p:gens){
   bool fixes=true;for(M u=used;u;u&=u-1){int i=__builtin_ctzll(u);if(p[i]!=i){fixes=false;break;}}
   if(!fixes)continue;for(M u=(all^unused);u;u&=u-1){int i=__builtin_ctzll(u);if(unused&bit(p[i])){fixes=false;break;}}
   if(!fixes)continue;
   for(M v=d;v;v&=v-1){int i=__builtin_ctzll(v);int j=p[i];if(j<i&&(d&bit(j)))d^=bit(i);}
  }
 }
 int lsave[165],psave[165];if(concur){copy(gl,gl+165,lsave);copy(gp,gp+165,psave);}int save[100];int saveU[100];M saveFib[64];if(fiberOn){copy(un,un+F,saveU);copy(facImg,facImg+N,saveFib);}M saveAllow[64];if(geom0)copy(allowed,allowed+N,saveAllow);for(M z=d;z;z&=z-1){int s=__builtin_ctzll(z);chosen[target]=s;srcImage[s]=target;
  for(int f:inc[target]){save[f]=un[f];un[f]|=c[s];byF[f]|=bit(s);}
  if(geom0){for(int i=0;i<n;i++)if(i!=target&&chosen[i]>=0)for(int j=0;j<i;j++)if(j!=target&&chosen[j]>=0){int u=c[s]|c[chosen[i]]|c[chosen[j]];M pl=geo[target][i][j];for(M k=nearby[u]&~used&~bit(s);k;k&=k-1)allowed[__builtin_ctzll(k)]&=pl;
 if(doCyclic){auto parts=dPart[s][chosen[i]][chosen[j]];M maps[3]={diagTarget[target][i][j],diagTarget[target][j][i],diagTarget[i][j][target]};for(int z=0;z<3;z++)for(M k=parts[z]&~used&~bit(s);k;k&=k-1){M &x=allowed[__builtin_ctzll(k)];if(x&~maps[z])ncyc++;x&=maps[z];}}}}
  bool ok=true;if(fiberOn)ok=fiberClose(s,target,used|bit(s),saveU);if(concur&&ok){for(int i=0;i<n&&ok;i++)if(i!=target&&chosen[i]>=0){int e=chordix[i][target];for(int T:sl[s][chosen[i]])if(!putline(T,e)){ok=false;break;}}}
  int am=matA.piv.size(),em=matE.piv.size();if(ok&&modOn)ok=modadd(s,target);if(ok&&sixOn)ok=appliesSix(s,used|bit(s));int qh=histQ.size(),qe=evQ.size();if(ok&&qtOn)ok=addCellQ(target);if(ok&&rec(used|bit(s),pending^bit(target)))return true;if(qtOn)rewindQ(qh,qe);if(modOn){matA.reset(am);matE.reset(em);}
  for(int f:inc[target]){un[f]=save[f];byF[f]^=bit(s);}
  if(fiberOn){copy(saveU,saveU+F,un);copy(saveFib,saveFib+N,facImg);}if(concur){copy(lsave,lsave+165,gl);copy(psave,psave+165,gp);}if(geom0)copy(saveAllow,saveAllow+N,allowed);chosen[target]=-1;srcImage[s]=-1;if(timeout0)return false;
 }
 return false;
}
int main(int argc,char**argv){limit0=argc>1?stoll(argv[1]):100000;cin>>n>>F;for(int i=0;i<F;i++){cin>>tar[i];tarSz[i]=sz(tar[i]);for(int t=0;t<n;t++)if((member[t][i]=(tar[i]>>t)&1))inc[t].push_back(i);}int nq;cin>>nq;while(nq--){int q[4];for(auto &v:q)cin>>v;sort(q,q+4);do{geo[q[0]][q[1]][q[2]]|=bit(q[3]);}while(next_permutation(q,q+4));}geom0=argc<3||atoi(argv[2]);concur=argc>2&&atoi(argv[2])>=2;doCyclic=argc>2&&atoi(argv[2])>=3;
 if(concur){ifstream fi(string("/tmp/ico_chords")+to_string(n)+".dat");int p,k,m;fi>>p>>k>>m;assert(p==n&&k==n*(n-1)/2);int t=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)chordix[i][j]=chordix[j][i]=t++;while(m--){int a,b,x;fi>>a>>b>>x;cx[a][b]=cx[b][a]=x;}assert(fi);if(doCyclic){
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++)if(i!=j&&i!=k&&j!=k)for(int h=0;h<n;h++)if(i!=h&&j!=h&&k!=h&&cx[chordix[i][j]][chordix[k][h]]>0)diagTarget[i][j][k]|=bit(h);
 }}
 qtOn=argc>2&&atoi(argv[2])>=4;jointOn=argc>2&&atoi(argv[2])>=5;if(qtOn)readQ();sixOn=argc>2&&atoi(argv[2])>=6;if(sixOn)readsix();concur=false;modOn=argc>2&&atoi(argv[2])>=7;if(modOn)modread();fiberOn=argc>2&&atoi(argv[2])>=8;int nt;cin>>nt;
 for(int m=0;m<nt;m++){string id;int gs;cin>>id>>N;typeNow=id;fiberEmpty=fiberCap=fiberAdded=0;for(int i=0;i<N;i++)cin>>c[i];cin>>gs;gens.assign(gs,vector<int>(N));for(auto&p:gens)for(int&i:p)cin>>i;all=bit(N)-1;dif=N-n;for(int a=0;a<11;a++)father0[a]=a;
 int nonzero=2047;for(int i=0;i<N;i++){if(sz(c[i])==1)nonzero^=c[i];if(sz(c[i])==2){int a=__builtin_ctz(c[i]),b=__builtin_ctz(c[i]^(1<<a));father0[rootx(a)]=rootx(b);}}
 int rank0[2048];M alltr=0;for(int i=0;i<N;i++)if(sz(c[i])==4)alltr|=bit(i);
 for(int k=0;k<2048;k++){M v=0;for(int h=0;h<N;h++)if((k&c[h])==c[h])v|=bit(h);in[k]=v;if(v&alltr)rank0[k]=3;else{int cls=0;for(int i=0;i<11;i++)if((k&nonzero)&(1<<i))cls|=1<<rootx(i);rank0[k]=min(3,sz(cls));}}
 if(id.rfind("graph",0)==0){int z=id[5]-'0';string v=id.substr(id.find('_')+1);assert(v.size()==12);int u[11],w[11],slot=z,t=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){for(int dir=0;dir<2;dir++)for(int c0=0;c0<v[t+dir]-'0';c0++){u[slot]=i;w[slot++]=j;}t+=2;}assert(slot==11);for(int a=0;a<2048;a++){int p[4]={0,1,2,3},d=0;auto rt=[&](int i){while(p[i]!=i)i=p[i];return i;};for(int j=z;j<11;j++)if(a&(1<<j)){int b=rt(u[j]),c=rt(w[j]);if(b!=c){p[b]=c;d++;}}rank0[a]=d;}}else assert(false);
 for(int k=0;k<2048;k++){M h=0;if(sz(k)<=6)for(int l=0;l<N;l++){int j=k|c[l];if(sz(j)<=3+rank0[j])h|=bit(l);}nearby[k]=h;}
  if(modOn)modclass();if(sixOn)setsix();nd4=ncyc=0;
 if(doCyclic){for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++)fill(dPart[i][j][k],dPart[i][j][k]+3,0);
 for(int u=0;u<2048;u++)if(sz(u)<=6&&sz(in[u])>=4){M K=in[u];int v=0;for(M x=K;x;x&=x-1)v|=c[__builtin_ctzll(x)];if(v!=u||sz(u)-rank0[u]-1!=2)continue;
 vector<int>cycle;int first=__builtin_ctzll(K),last=-1,p=first;while(true){cycle.push_back(p);int nn=0,next=-1;for(M x=K&~bit(p);x;x&=x-1){int j=__builtin_ctzll(x),v=c[p]|c[j];if(sz(v)-rank0[v]-1==1){nn++;if(j!=last)next=j;}}
 assert(nn==2&&next>=0);last=p;p=next;if(p==first)break;assert(cycle.size()<sz(K));}assert(cycle.size()==sz(K));
 int m=cycle.size();for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)for(int g=b+1;g<m;g++)for(int d=g+1;d<m;d++){
 int x[4]={cycle[a],cycle[b],cycle[g],cycle[d]},ord[4]={0,1,2,3};nd4++;do{int t=(ord[0]+2)%4;int z=ord[1]==t?0:ord[2]==t?1:2;dPart[x[ord[0]]][x[ord[1]]][x[ord[2]]][z]|=bit(x[ord[3]]);}while(next_permutation(ord,ord+4));}
 }}
  int trade4Count=0;if(doCyclic){unordered_map<unsigned,vector<pair<int,int>>>D;for(int a=0;a<N;a++)for(int b=0;b<a;b++)D[(c[a]|c[b])|((c[a]&c[b])<<11)].push_back({a,b});for(auto &entry:D){auto &Z=entry.second;for(int j=0;j<Z.size();j++)for(int i=0;i<j;i++){int x[4]={Z[i].first,Z[j].first,Z[i].second,Z[j].second},ord[4]={0,1,2,3};trade4Count++;do{int t=(ord[0]+2)%4;int z=ord[1]==t?0:ord[2]==t?1:2;dPart[x[ord[0]]][x[ord[1]]][x[ord[2]]][z]|=bit(x[ord[3]]);}while(next_permutation(ord,ord+4));}}}
  if(concur){
   bool indep[11][11]={},parallelUsed[11]={};bool unif=id.find('_')==string::npos;int maskT[165],numT=0;bool validT[165];
   for(int i=0;i<N;i++){if(sz(c[i])==2){for(int j=0;j<11;j++)if(c[i]&(1<<j))parallelUsed[j]=true;}if(sz(c[i])==3)for(int a=0;a<11;a++)for(int b=a+1;b<11;b++)if((c[i]&(1<<a))&&(c[i]&(1<<b)))indep[a][b]=true;}
   for(int a=0;a<11;a++)for(int b=a+1;b<11;b++)if(unif||(parallelUsed[a]&&parallelUsed[b]&&rootx(a)!=rootx(b)))indep[a][b]=true;
   for(int a=0;a<11;a++)for(int b=a+1;b<11;b++)for(int d=b+1;d<11;d++){int k=(1<<a)|(1<<b)|(1<<d);maskT[numT]=k;inT[numT]=in[k]!=0;validT[numT++]=indep[a][b]||indep[a][d]||indep[b][d];}
   for(int a=0;a<N;a++)for(int b=0;b<N;b++)sl[a][b].clear();
   for(int q=0;q<2048;q++)if(sz(q)==4&&sz(in[q])>=2)for(M v=in[q];v;v&=v-1){int i=__builtin_ctzll(v);for(M h=v&(v-1);h;h&=h-1){int j=__builtin_ctzll(h);for(int l=0;l<numT;l++)if(validT[l]&&(maskT[l]&q)==maskT[l]){sl[i][j].push_back(l);sl[j][i].push_back(l);}}}
   for(int i=0;i<N;i++)for(int j=0;j<N;j++){auto&h=sl[i][j];sort(h.begin(),h.end());h.erase(unique(h.begin(),h.end()),h.end());}
  }
  vector<int>orbMin(N);for(int i=0;i<N;i++){M orb=bit(i);M old;do{old=orb;for(M u=old;u;u&=u-1){int j=__builtin_ctzll(u);for(auto &g:gens)orb|=bit(g[j]);}}while(orb!=old);orbMin[i]=__builtin_ctzll(orb);}
  for(int md=0;md<1;md++){badPair=badJoint=badJointStrict=0;prunedCone=prunedMeet=0;bool yes=false;timeout0=false;nodes=0;int bound0=0;
   for(int a=0;a<=dif&&(!a||sz(c[0])>1)&&!yes&&!timeout0;a++){if(orbMin[a]!=a)continue;unused=all^((bit(a))-1);dif=N-n-a;for(int t0=0;t0<(n==32?2:1)&&!yes&&!timeout0;t0++){fill(un,un+F,0);fill(byF,byF+F,0);fill(chosen,chosen+n,-1);
     fill(gl,gl+165,-1);fill(gp,gp+165,-1);fill(allowed,allowed+N,bit(n)-1);chosen[t0]=a;fill(srcImage,srcImage+64,-1);srcImage[a]=t0;for(int f:inc[t0]){un[f]=c[a];byF[f]=bit(a);}
     // lower-index slots are forced omitted. in[...] still contains them, so exact effective budgets in this implementation count all surplus, not reduced a.
     dif=N-n;bool initOK=true;if(qtOn){initQ();initOK=addCellQ(t0);}if(modOn){matA.init(8);matE.init(32);if(initOK)initOK=modadd(a,t0);}if(fiberOn){fill(facImg,facImg+N,bit(n)-1);int zz[100]={};if(initOK)initOK=fiberClose(a,t0,bit(a),zz);}if(initOK)yes=rec(bit(a),(bit(n)-1)^bit(t0));}
    dif=N-n;
   }
   cout<<id<<" n,circuits "<<n<<" "<<N<<" branches "<<nodes<<" projective-rejections "<<prunedMeet<<" inadmissible-intersections "<<prunedCone<<" cyclic-quads "<<nd4<<" cyclic-mask-trims "<<ncyc<<" strict-private-pairs "<<badPair<<" joint-quota "<<badJoint<<" subunit-sum "<<badJointStrict<<" six-cycles "<<sixNum<<" six-mask-trims "<<sixTrim<<" six-rejections "<<sixReject<<" all-balanced-four "<<trade4Count<<" mod-rank-rejected "<<modFail<<" "<<"fiber-empty "<<fiberEmpty<<" fiber-cap "<<fiberCap<<" virtual-additions "<<fiberAdded<<" "<<(timeout0?"OPEN":yes?"FOUND":"NONE")<<endl;if(yes){cout<<"assignment "<<id;for(int i=0;i<n;i++)cout<<" "<<c[chosen[i]];cout<<endl;}
  }
 }
}
