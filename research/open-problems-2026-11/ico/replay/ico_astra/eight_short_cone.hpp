// Every local relation vanishes on ALL label slots in the linear span of the chosen quotient circuit.
// 32 true original facet rows, 30 target columns. Propagating zero support across a+b=c+d is monotone and exact as a NECESSITY.
using UM=uint32_t;UM pp[30],nn[30],BJ[30];int carrier[64];M shortmask;
#include "joint_stress_hall.hpp"
#include "eight_intrinsic_planes.hpp"
#include "eight_virtual_short.hpp"
long long gfail=0,gpriv=0,shortfail=0;void gread(){JSread();ifstream op("/tmp/ico_opp30.dat");for(int&i:eightOpp)op>>i;assert(op);ifstream f("/tmp/ico_sixP_balances.dat");for(int j=0;j<30;j++){f>>pp[j]>>nn[j];BJ[j]=pp[j]|nn[j];assert(__builtin_popcount(BJ[j])==4);}assert(f);}
UM close0(UM E,UM z){for(;;){UM zz=z;for(UM v=E;v;v&=v-1){int j=__builtin_ctz(v);if((pp[j]&~z)==0)z|=nn[j];if((nn[j]&~z)==0)z|=pp[j];}if(z==zz)return z;}}
bool gtest(M used){for(int s=0;s<N;s++){int t=mandatedPartner[s];if(t<0)continue;if(!(unused&bit(s)))return false;if(used&bit(t)){int v=eightOpp[srcImage[t]];if(used&bit(s)){if(srcImage[s]!=v)return false;}else{if(!(allowed[s]&bit(v)))return false;allowed[s]=bit(v);}}}if(!virtualCheck(used))return false;int selectedshort=sz(used&shortmask);if(selectedshort+min(n-sz(used),sz(unused&~used&shortmask))<needJS){shortfail++;return false;}
 UM eq[11]={},zz[11]={};if(!JSclose(used,eq))return false;
 for(int f:realFs)for(int t=un[f];t;t&=t-1)zz[__builtin_ctz(t)]|=1u<<mf[f];
 for(int l=0;l<11;l++){zz[l]=close0(eq[l],zz[l]);if(zz[l]==~0u){gfail++;return false;}}
 array<vector<int>,11>priv;
 for(int j=0;j<n;j++)if(chosen[j]>=0){int x=c[chosen[j]];UM reached=0,over=0;for(int t=x;t;t&=t-1){UM r=~zz[__builtin_ctz(t)];over|=r&reached;reached|=r;}if((reached|BJ[j])!=~0u){gfail++;return false;}
 for(int t=x;t;t&=t-1){int l=__builtin_ctz(t);for(UM v=~(over|zz[l]|BJ[j]);v;v&=v-1){int e=__builtin_ctz(v)*n+j;for(int k:priv[l])if(tabQ[e*ncells+k]>scaleQ){gpriv++;return false;}priv[l].push_back(e);}}}
 int still=0;if(sz(used)<=17||sz(used)%3==0){for(int j=0;j<n;j++)if(chosen[j]<0){UM v=1u<<j,opt[11];for(int l=0;l<11;l++)opt[l]=~close0(eq[l],zz[l]|BJ[j]);bool any=false,maybe=false;
 for(M h=unused&~used;h;h&=h-1){int s=__builtin_ctzll(h);if(!(allowed[s]&v))continue;bool ok=true;UM found=0;for(int k=c[s];k;k&=k-1){UM r=opt[__builtin_ctz(k)];if(!r){ok=false;break;}found|=r;}if(!ok||(found|BJ[j])!=~0u)allowed[s]&=~M(v);else{any=true;maybe|=sz(c[s])<4;}}
 if(!any){gfail++;return false;}still+=maybe;}}
 else still=30;
 if(selectedshort+still<needJS){shortfail++;return false;}return true;}
