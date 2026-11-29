// True starting cone K_D; imposing the actual positive assignments never permits taking a maximalized zero as positive.
// If two slots are on the same projective quotient line as a failed circuit's endpoints, the entire local residual annihilates both.
using UM=uint32_t;
struct PQF{vector<UM>r;vector<vector<unsigned long long>> targets,rows;unordered_map<UM,UM>cache;
 UM pos(UM v){auto it=cache.find(v);if(it!=cache.end())return it->second;if(cache.size()>150000)cache.clear();int w=(r.size()+63)/64;
 vector<unsigned long long> B(w,~0ULL);if(r.size()%64)B.back()=(1ULL<<(r.size()%64))-1;
 for(UM j=v;j;j&=j-1){int k=__builtin_ctz(j);for(int i=0;i<w;i++)B[i]&=targets[k][i];}
 UM p=0;for(int i=0;i<w;i++)for(auto z=B[i];z;z&=z-1){p|=r[i*64+__builtin_ctzll(z)];if(p==(1u<<30)-1)break;}return cache[v]=p;
 }};
map<UM,PQF> Ztab;UM ZB[32],allrows=(1u<<30)-1,ptmask=0;int lineId[11],nshort;
void zread(const char*fn){ifstream f(fn);int n;f>>n;assert(n>=1);while(n--){UM m;int z;f>>m>>z;assert(z>0);auto&p=Ztab[m];p.r.resize(z);for(UM&q:p.r)f>>q;}for(UM&t:ZB)f>>t;assert(f);
 for(auto &[v,p]:Ztab){int w=(p.r.size()+63)/64;p.targets.assign(32,vector<unsigned long long>(w));for(int k=0;k<(int)p.r.size();k++)for(int j=0;j<32;j++)if(j<30&&!(p.r[k]>>j&1))p.targets[j][k>>6]|=1ULL<<(k%64);}}
long long zchecks=0,zfailed=0,pfailed=0;
bool ztest(){zchecks++;UM usedJ[11]={},L[11]={},V=0;
 for(int j=0;j<32;j++)if(chosen[j]>=0){int m=c[chosen[j]];UM v=1u<<j;
  if(ptmask&v){if(sz(m)!=2)return false;int i=__builtin_ctz(m),k=lineId[i];L[k]|=v;V|=v;}
  for(int h=m;h;h&=h-1)usedJ[__builtin_ctz(h)]|=v;
 }
 int num=0,ones=0;for(UM l:L)if(l){num++;ones+=__builtin_popcount(l)==1;}
 if((__builtin_popcount(ptmask)==3&&num>1)||(V==ptmask&&num==2&&ones)){zfailed++;return false;}
 UM zrow[11]={},rows[11];int depth=0;for(int j=0;j<n;j++)depth+=chosen[j]>=0;
 for(int f:realFs){int i=mf[f];for(int h=un[f];h;h&=h-1)zrow[__builtin_ctz(h)]|=1u<<i;}
 for(int l=0;l<11;l++){auto &cone=Ztab.at(ptmask&~L[lineId[l]]);rows[l]=cone.pos(zrow[l]);if(!rows[l]){zfailed++;return false;}}
 // A positive assigned circuit forces ALL of its zero target coordinates simultaneously.
 // Compute forward (c,j)-domains from exact cone faces, including extra zeroes forced by faces of omitted source vertices.
 if(depth<=17||(depth&3)==0){for(int j=0;j<n;j++)if(chosen[j]<0){UM target=1u<<j,rr[11];bool supported=false;
  for(int l=0;l<11;l++){UM d0=ptmask&~L[lineId[l]];if(ptmask&target)d0&=~target;rr[l]=Ztab.at(d0).pos(zrow[l]|ZB[j]);}
  for(int t=0;t<N;t++)if(srcImage[t]<0&&(allowed[t]&target)){UM pp=0;bool ok=true;for(int h=c[t];h;h&=h-1){UM b0=rr[__builtin_ctz(h)];if(!b0){ok=false;break;}pp|=b0;}
   if(!ok||(pp|ZB[j])!=allrows){allowed[t]&=~M(target);}else supported=true;}
  if(!supported){zfailed++;return false;}
 }}

 array<vector<int>,11>priv;
 for(int j=0;j<32;j++)if(chosen[j]>=0){int labels=c[chosen[j]];UM possible=0,over=0;for(int h=labels;h;h&=h-1){UM v=rows[__builtin_ctz(h)];over|=possible&v;possible|=v;}if((possible|ZB[j])!=allrows){zfailed++;return false;}
  if(qtOn){UM singles=possible&~(over|ZB[j]);for(int h=labels;h;h&=h-1){int l=__builtin_ctz(h);for(UM v=singles&rows[l];v;v&=v-1){int i=__builtin_ctz(v),e=i*32+j;for(int g:priv[l])if(tabQ[e*ncells+g]>scaleQ){pfailed++;return false;}priv[l].push_back(e);}}}}
 return true;}
