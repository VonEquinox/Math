from pathlib import Path
s=Path('pair_boundary_unrestricted_low_extend.cpp').read_text()
a=s.index('void terminal(){');b=s.index('void roots(',a)
s=s[:a]+'''using Bin=array<signed char,72>;vector<Bin> YYcache;array<signed char,48> maxwh{};
void setmax(){for(int t=0;t<35;t++){int v=wh[wid[127^tr[t]]];for(int j:zeros)if(tr[t]>>j&1)v+=4;assert(-126<=v&&v<=126);maxwh[t]=v;}}
bool dom(Bin const&y){
#ifdef __SSE2__
 for(int i=0;i<3;i++){auto b=_mm_loadu_si128((__m128i const*)(&y[16*i])),m=_mm_loadu_si128((__m128i const*)(&maxwh[16*i]));if(_mm_movemask_epi8(_mm_cmpgt_epi8(b,m)))return false;}
#else
 for(int t=0;t<35;t++)if(y[t]>maxwh[t])return false;
#endif
 return true;}
void runframe(Bin const&y){if(!dom(y))return;u64 f=0;for(int t=0;t<35;t++){int r=maxwh[t]-y[t];assert(r>=0&&r%8==0);cap4[t]=r/8;if(!r)f|=1ull<<t;}I21 y2;for(int e=0;e<21;e++)y2[e]=y[48+e];pick22(zeros,f,y2);}
void terminal(){ttotal++;co2={};for(int t=0;t<35;t++)if(Tm[t])for(int e:te[t])co2[e]+=Tm[t];Bin y{};for(int t=0;t<35;t++){int v=y4base[t]+8*Tm[t];for(int e:te[t])v+=4*(P[e]-co2[e]);assert(abs(v)<126);y[t]=v;}for(int k=0;k<21;k++){int a=__builtin_ctz((unsigned)edge[k]),b=__builtin_ctz((unsigned)(edge[k]^(1<<a)));int v=y2base[k]-4*(pd[a]+pd[b])+4*(P[k]+co2[k]);assert(abs(v)<126);y[48+k]=v;}YYcache.push_back(y);}
'''+s[b:]
s='#include <emmintrin.h>\n'+s
s=s[:s.index('#ifndef BOUNDARY_CONTROL')]+'''using K0=pair<BSeven,u32>;int cvE[240][3][256]{};vector<int>sgperm;struct Raw{int idx,wt;array<short,25>ids{};};map<K0,vector<Raw>> hk;map<BSeven,pair<BSeven,vector<int>>> ucan;
pair<BSeven,vector<int>>& normu(BSeven const&u){if(ucan.count(u))return ucan.at(u);BSeven v=u;sort(v.begin(),v.begin()+2);sort(v.begin()+2,v.end());vector<int>good;for(int i=0;i<240;i++){auto&pi=permutations7[sgperm[i]];bool ok=true;for(int j=0;j<7;j++)if(v[pi[j]]!=u[j])ok=false;if(ok)good.push_back(i);}assert(!good.empty());return ucan.emplace(u,make_pair(v,good)).first->second;}
int main(int ac,char**av){assert(ac==2||ac==4);ifstream f(av[1]);int nl,nc,l=ac==4?atoi(av[2]):0,r=ac==4?atoi(av[3]):INT_MAX;f>>Hh>>C32>>N22>>Bn>>Cn>>nl>>nc;targetK=11;::init();L::init();init22();for(int t=0;t<35;t++){ri[tr[t]]=t;int x=0;for(int e=0;e<21;e++)if((tr[t]&edge[e])==edge[e])te[t][x++]=e;assert(x==3);}for(int k=0;k<21;k++){int a=__builtin_ctz((unsigned)edge[k]),b=__builtin_ctz((unsigned)(edge[k]^(1<<a)));ep[a][b]=ep[b][a]=k;incE[a]|=1<<k;incE[b]|=1<<k;for(int j=0;j<7;j++)if(!(edge[k]>>j&1))rootT[j][k]=ri[edge[k]|(1<<j)];}for(int t=0;t<128;t++)for(int k=0;k<21;k++)if(pop(t&edge[k])==1)cm[t]|=1<<k;
 for(int g=0;g<5040;g++)if(pm[g][3]==3){int i=sgperm.size();sgperm.push_back(g);for(int blk=0;blk<3;blk++)for(int x=0;x<256;x++){int m=0;for(int b=0;b<8;b++)if((x>>b&1)&&(8*blk+b)<21)m|=1<<er[pm[g][edge[8*blk+b]]];cvE[i][blk][x]=m;}}assert(sgperm.size()==240);
 int labels=0;vector<int>ww(nc);for(int i=0;i<nc;i++){Raw z;z.idx=i;int at=0;for(int k=0;k<C32;k++){Bv b;for(int&x:b)f>>x;z.ids[at++]=mk(b);}for(int k=0;k<N22;k++){int a;f>>a;z.ids[at++]=a;}BSeven u;for(int&x:u)f>>x;u32 D;int sg;f>>D>>sg>>z.wt;assert(sg*z.wt==240);string s;getline(f,s);for(int j=0;j<sg;j++)getline(f,s);labels+=z.wt;ww[i]=z.wt;if(i<l||i>=r)continue;
 auto &[v,poss]=normu(u);int best=-1;u32 lo=UINT_MAX;for(int k:poss){u32 y=cvE[k][0][D&255]|cvE[k][1][(D>>8)&255]|cvE[k][2][D>>16];if(y<lo)lo=y,best=k;}assert(best>=0);int g=sgperm[best];for(int h=0;h<C32;h++)z.ids[h]=pc[g][z.ids[h]];for(int h=C32;h<C32+N22;h++)z.ids[h]=permutations7[g][z.ids[h]];sort(z.ids.begin()+C32,z.ids.begin()+C32+N22);hk[{v,lo}].push_back(z);}
 assert(labels==nl);cerr<<"marked high reps "<<min(r,nc)-l<<" normalized degree/boundary frames "<<hk.size()<<endl;vector<array<long long,5>>st(nc);int done=0,ng=0;long long totalrepresented=0;for(auto &[k,pool]:hk){bb=k.first;DE=k.second;int d=11-Hh;for(int t=0;t<35;t++){int u=0;for(int j=0;j<7;j++)if(tr[t]>>j&1)u+=bb[j];y4base[t]=-11-d*sg(127^tr[t],3)+Bn-Cn+2*u;}for(int e=0;e<21;e++){int u=0;for(int j=0;j<7;j++)if(edge[e]>>j&1)u+=bb[j];y2base[e]=-11-d*sg(edge[e],3)+Bn+Cn-2*u;}YYcache.clear();auto w=pcan;pairgen(0,Bn,0);auto pairs=pcan-w;totalrepresented+=pool.size()*YYcache.size();
 for(auto&z:pool){auto&v=st[z.idx];v[0]=pairs;v[1]=YYcache.size();if(!YYcache.empty()){hi.assign(z.ids.begin(),z.ids.begin()+C32);zeros.assign(z.ids.begin()+C32,z.ids.begin()+C32+N22);wh={};for(int id:hi)for(int q=0;q<64;q++)wh[q]+=fw[id][q];setmax();auto a=cand3,b=whole,c=lower;for(Bin const&y:YYcache)runframe(y);v[2]=cand3-a;v[3]=whole-b;v[4]=lower-c;}done++;}ng++;if(ng%1000==0)cerr<<"normalized groups "<<ng<<" raw reps "<<done<<" signed marks generated "<<ttotal<<" expanded "<<totalrepresented<<endl;}
 assert(done==min(r,nc)-l);for(int i=l;i<min(r,nc);i++)cout<<"case "<<i<<" high orbit "<<ww[i]<<" pair reps "<<st[i][0]<<" boundary-constrained target multisets "<<st[i][1]<<" nonnegative full fourth "<<st[i][3]<<'\\n';
 cout<<"COMPLETE h "<<Hh<<" high32 "<<C32<<" high221 "<<N22<<" selected high range "<<l<<' '<<min(r,nc)<<" pairs "<<pvis<<" orbit reps "<<pcan<<" nonroot graphs "<<pre<<" root-eligible "<<compv<<" integral triangle targets "<<ttotal<<" ternary high matches "<<cand3<<" full fourth "<<whole<<" exact orientation nodes "<<lower<<" native systems zero"<<endl;cerr<<"native normalized groups "<<ng<<" raw orbit targets "<<totalrepresented<<endl;return 0;}
''';Path('pair_boundary_cached.cpp').write_text(s)
