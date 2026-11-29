// Every local relation vanishes on ALL label slots in the linear span of the chosen quotient circuit.
// 32 true original facet rows, 30 target columns. Propagating zero support across a+b=c+d is monotone and exact as a NECESSITY.
using UM=uint32_t;UM pp[30],nn[30],BJ[30];int carrier[64];M shortmask;
long long gfail=0,gpriv=0,shortfail=0;void gread(){ifstream f("/tmp/ico_sixP_balances.dat");for(int j=0;j<30;j++){f>>pp[j]>>nn[j];BJ[j]=pp[j]|nn[j];assert(__builtin_popcount(BJ[j])==4);}assert(f);}
UM close0(UM E,UM z){for(;;){UM zz=z;for(UM v=E;v;v&=v-1){int j=__builtin_ctz(v);if((pp[j]&~z)==0)z|=nn[j];if((nn[j]&~z)==0)z|=pp[j];}if(z==zz)return z;}}
bool gtest(M used){int selectedshort=sz(used&shortmask);if(selectedshort+min(n-sz(used),sz(unused&~used&shortmask))<9){shortfail++;return false;}
 UM eq[11]={},zz[11]={};for(int t=0;t<n;t++){int s=chosen[t];if(s>=0){for(int k=carrier[s];k;k&=k-1)eq[__builtin_ctz(k)]|=1u<<t;}
 else{bool may=false;for(M a=(unused&~used)&shortmask;a;a&=a-1)if(allowed[__builtin_ctzll(a)]&bit(t)){may=true;break;}if(!may)for(int l=0;l<11;l++)eq[l]|=1u<<t;}}
 for(int f:realFs)for(int t=un[f];t;t&=t-1)zz[__builtin_ctz(t)]|=1u<<mf[f];
 for(int l=0;l<11;l++){zz[l]=close0(eq[l],zz[l]);if(zz[l]==~0u){gfail++;return false;}}
 array<vector<int>,11>priv;
 for(int j=0;j<n;j++)if(chosen[j]>=0){int x=c[chosen[j]];UM reached=0,over=0;for(int t=x;t;t&=t-1){UM r=~zz[__builtin_ctz(t)];over|=r&reached;reached|=r;}if((reached|BJ[j])!=~0u){gfail++;return false;}
 for(int t=x;t;t&=t-1){int l=__builtin_ctz(t);for(UM v=~(over|zz[l]|BJ[j]);v;v&=v-1){int e=__builtin_ctz(v)*n+j;for(int k:priv[l])if(tabQ[e*ncells+k]>scaleQ){gpriv++;return false;}priv[l].push_back(e);}}}
 int still=0;if(sz(used)<=17||sz(used)%3==0){for(int j=0;j<n;j++)if(chosen[j]<0){UM v=1u<<j,opt[11];for(int l=0;l<11;l++)opt[l]=~close0(eq[l],zz[l]|BJ[j]);bool any=false,maybe=false;
 for(M h=unused&~used;h;h&=h-1){int s=__builtin_ctzll(h);if(!(allowed[s]&v))continue;bool ok=true;UM found=0;for(int k=c[s];k;k&=k-1){UM r=opt[__builtin_ctz(k)];if(!r){ok=false;break;}found|=r;}if(!ok||(found|BJ[j])!=~0u)allowed[s]&=~M(v);else{any=true;maybe|=sz(c[s])<4;}}
 if(!any){gfail++;return false;}still+=maybe;}}
 else still=30;
 if(selectedshort+still<9){shortfail++;return false;}return true;}
