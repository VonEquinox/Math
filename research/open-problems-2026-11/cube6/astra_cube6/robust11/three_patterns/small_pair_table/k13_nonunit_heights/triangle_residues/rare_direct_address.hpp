#pragma GCC push_options
#pragma GCC optimize("O3")
namespace SparseBank{
struct CP{Sig g,ids;};std::vector<CP> tv[2];std::vector<unsigned> off,codev;int privB=-1,privC=-1,check=0;Sig ph[2][42];I7 charge[2][42];std::map<Sig,std::vector<R>> ca;size_t cells=0;long long probes=0,rows=0;
void comb(int ty,int n,int j,int lo,Sig s,Sig ids){if(!n){tv[ty].push_back({s,ids});return;}for(int a=lo;a<42;a++)comb(ty,n-1,j+1,a,s^ph[ty][a],ids|(Sig(a)<<(6*j)));}
void make(){if(privB==b&&privC==cnt[2])return;privB=b;privC=cnt[2];ca.clear();cells=0;check=0;for(int k=0;k<2;k++){assert(fam[k+1].size()==42);tv[k].clear();for(int a=0;a<42;a++){auto&c=rr[fam[k+1][a]].c;int i=0,j=0;while(c[i]!=(k?-2:0))i++;while(c[j]!=(k?-1:-3))j++;ph[k][a]=k?Sig(1)<<ep[i][j]:Switch::pay[i][j];charge[k][a]={};charge[k][a][i]++;if(k)charge[k][a][j]--;};comb(k,k?privC:privB,0,0,0,0);}
 off.assign((1<<21)+1,0);for(auto const&x:tv[0])for(auto const&y:tv[1])off[(x.g^y.g)+1]++;for(int i=1;i<off.size();i++)off[i]+=off[i-1];assert(off.back()==tv[0].size()*tv[1].size());codev.resize(off.back());auto cur=off;for(auto const&x:tv[0])for(auto const&y:tv[1])codev[cur[x.g^y.g]++]=x.ids|(y.ids<<(6*privB));}
using Canon=std::pair<Sig,UL>;
Canon canon(R const&r){int a[6]{},q=b+cnt[2];for(int j=0;j<q;j++)a[j]=int(r.ids>>(9*j)&511);std::sort(a,a+q);UL n=0;for(int j=0;j<q;j++)n|=UL(a[j])<<(9*j);return {r.mc,n};}
ViewR get(Sig sg){if(b+cnt[2]<4||b+cnt[2]>5)return getRareSlow(sg);make();if(cells>165000||ca.size()>70000){ca.clear();cells=0;}auto it=ca.find(sg);if(it==ca.end()){auto&o=ca[sg];int q=b+cnt[2];for(unsigned j=off[sg];j<off[sg+1];j++){auto x=codev[j];I7 m{};UL ids=0;for(int k=0;k<q;k++){int a=(x>>(6*k))&63,ty=k>=b;ids|=UL(fam[ty+1][a])<<(9*k);for(int i=0;i<7;i++)m[i]+=charge[ty][a][i];}o.push_back({sg,Sig(JointSwitch::pack(m)),ids});}
 probes++;rows+=o.size();cells+=o.size();if(!o.empty()&&check<5){auto f=getRareSlow(sg);std::vector<Canon>a0,b0;for(auto const&x:o)a0.push_back(canon(x));for(auto p=f.f;p!=f.t;++p)b0.push_back(canon(*p));std::sort(a0.begin(),a0.end());std::sort(b0.begin(),b0.end());assert(a0==b0);check++;}
 it=ca.find(sg);}
 auto&v=it->second;return v.empty()?ViewR{nullptr,nullptr}:ViewR{v.data(),v.data()+v.size()};}
}
ViewR getRare(Sig s){return SparseBank::get(s);}
#pragma GCC pop_options
