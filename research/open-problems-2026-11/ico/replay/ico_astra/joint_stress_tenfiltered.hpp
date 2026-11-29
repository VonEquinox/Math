// Metric-free two-sided stress closure. r_v=beta_v(b_l) across l: vanishing on any spanning subfamily propagates horizontally.
// For each label-column, K^T r=0, so any coloop among not-yet-zero stress rows also vanishes. Optional supports are never made positive.
int JSsp[2048],JSco[32768],JSg[30],JSside[30];UM JSphys[32768],JSa[32768],JSb[32768];int needJS=9;long long JSreject=0,JSadd=0;
void JSread(){ifstream f("/tmp/ico_joint_stress.dat");for(int k=0;k<15;k++)for(int s=0;s<2;s++){int j;f>>j;JSg[j]=k;JSside[j]=s;}
 for(int&i:JSco)f>>i;assert(f);if(auto s=getenv("ICO_MINFAILED"))needJS=atoi(s);assert(needJS>=9&&needJS<=10);
 for(int m=1;m<32768;m++){int b=__builtin_ctz(m),lo=m^(1<<b);JSphys[m]=JSphys[lo];for(int j=0;j<30;j++)if(JSg[j]==b)JSphys[m]|=1u<<j;
 int j=b;JSa[m]=JSa[lo]|1u<<(JSg[j]+15*JSside[j]);j=b+15;JSb[m]=JSb[lo]|1u<<(JSg[j]+15*JSside[j]);}}
UM JSallowed(UM t){UM w=JSa[t&32767]|JSb[t>>15],a=w&32767,b=w>>15;return t&JSphys[(a&b)|JSco[a|b]];}
#include "physical_ten_gate.hpp"
bool JSclose(M used,UM*eq){constexpr UM total=(1u<<30)-1;int row[30];for(int v=0;v<30;v++){
 int s=chosen[v];if(s>=0)row[v]=carrier[s];else{int z=2047;for(M a=(unused&~used)&shortmask;a;a&=a-1){int h=__builtin_ctzll(a);if(allowed[h]&bit(v))z&=carrier[h];}row[v]=z;}}
 for(;;){bool change=false;fill(eq,eq+11,0);for(int v=0;v<30;v++)for(int h=row[v];h;h&=h-1)eq[__builtin_ctz(h)]|=1u<<v;
 for(int l=0;l<11;l++){UM free=total^eq[l],z=free^JSallowed(free);for(UM y=z;y;y&=y-1)row[__builtin_ctz(y)]|=1<<l;if(z){change=true;JSadd+=__builtin_popcount(z);}}
 if(!change)break;int poss=0;for(int v=0;v<30;v++){row[v]=JSsp[row[v]];poss+=row[v]!=2047;}if(poss<needJS){JSreject++;return false;}}
 // Maximum distinct failure count by actual circuit assignment: assigned targets fixed; omitted rows cannot each spend the same short circuit.
 int taken=0,freeT=0;for(int v=0;v<30;v++)if(row[v]!=2047){if(chosen[v]>=0)taken++;else freeT++;}if(taken+min(freeT,sz(unused&~used&shortmask))<needJS){JSreject++;return false;}
 // Hall on actual genuine-failure eligibility, with source and target both DISTINCT. An absent upper completion is never treated as a positive factor contribution.
 int remaining=needJS-taken;if(remaining>0){M edges[30]{};for(int v=0;v<30;v++)if(chosen[v]<0&&row[v]!=2047){for(M z=unused&~used&shortmask;z;z&=z-1){int r=__builtin_ctzll(z);if((allowed[r]&bit(v))&&JSsp[row[v]|carrier[r]]!=2047)edges[v]|=bit(r);}}
 auto mu=[&](int skipV,int skipS){int pre[64];fill(pre,pre+64,-1);int cnt=0;for(int v=0;v<30;v++)if(v!=skipV&&edges[v]){M seen=skipS<0?0:bit(skipS);auto aug=[&](auto&&self,int x)->bool{for(M r=edges[x]&~seen;r;r&=r-1){int i=__builtin_ctzll(r);if(seen&bit(i))continue;seen|=bit(i);if(pre[i]<0||self(self,pre[i])){pre[i]=x;return true;}}return false;};if(aug(aug,v))cnt++;if(cnt>=remaining)return remaining;}return cnt;};
 if(mu(-1,-1)<remaining){JSreject++;return false;}
 if(sz(used)%5==0&&sz(used)>=5&&sz(unused&~used&shortmask)<=remaining+1){for(int v=0;v<30;v++)if(chosen[v]<0){if(mu(v,-1)<remaining)for(M h=unused&~used&~edges[v];h;h&=h-1)allowed[__builtin_ctzll(h)]&=~bit(v);
 for(M h=unused&~used&shortmask;h;h&=h-1){int r=__builtin_ctzll(h);if((allowed[r]&bit(v))&&mu(v,r)+((edges[v]>>r)&1)<remaining)allowed[r]&=~bit(v);}}}}
 return physEligible(row,used,taken,freeT);}
