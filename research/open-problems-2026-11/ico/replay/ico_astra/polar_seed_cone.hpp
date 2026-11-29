// All three genuinely failed quotients on a common line. Four labels on this ℓ are in full Γ, all other labels in Γ_D.
// No support filled just because an extreme ray permits it.
struct FCon{vector<unsigned>r;array<bitset<512>,32> jc,fc;bitset<512> ALL;};
map<unsigned,FCon> Ztab;unsigned ZB[32],allrows=(1u<<30)-1,ptmask=0,linebits=0;
void zread(){ifstream f("/tmp/ico_polar3_cones.dat");int n;f>>n;assert(n==3);while(n--){unsigned mask;int z;f>>mask>>z;assert(0<z&&z<=512);auto &p=Ztab[mask];p.r.resize(z);for(unsigned& a:p.r)f>>a;}for(auto &x:ZB)f>>x;assert(f);
 for(auto &[h,p]:Ztab){for(int k=0;k<(int)p.r.size();k++){p.ALL[k]=1;for(int j=0;j<32;j++)if(!(p.r[k]&ZB[j]))p.jc[j].set(k);for(int i=0;i<30;i++)if((p.r[k]>>i)&1)p.fc[i].set(k);}}}
long long zchecks=0,zfailed=0,pfailed=0;
bool ztest(){zchecks++;array<bitset<512>,11> P;unsigned mask[11]={};for(int i=0;i<11;i++)P[i]=Ztab.at((linebits>>i&1)?0:ptmask).ALL;
 for(int j=0;j<32;j++)if(chosen[j]>=0)for(int k=c[chosen[j]];k;k&=k-1){int i=__builtin_ctz(k);auto&p=Ztab.at((linebits>>i&1)?0:ptmask);P[i]&=p.jc[j];if(P[i].none()){zfailed++;return false;}}
 for(int i=0;i<11;i++){auto&p=Ztab.at((linebits>>i&1)?0:ptmask);for(int f=0;f<30;f++)if((p.fc[f]&P[i]).any())mask[i]|=1u<<f;}
 for(int j=0;j<32;j++)if(chosen[j]>=0){unsigned allowed=0;for(int k=c[chosen[j]];k;k&=k-1)allowed|=mask[__builtin_ctz(k)];if((allowed|ZB[j])!=allrows){zfailed++;return false;}}return true;}
