// Two labelled halves enumerate actual 41/32 multisets of total 5 or 6 without storing their Cartesian product. For smaller controls, run split too; the compatibility rule is the canonical nondecreasing original order within each type. No stochastic keys or unresolved cutoffs.
struct DoubleRare{std::vector<R>L,H;int lb,lc,rb,rc;};
std::map<std::pair<int,int>,DoubleRare> splitdb;
struct ViewR{R const*f,*t;};std::map<UL,std::vector<R>> cacheRare;size_t rcacheCount=0;long long splitQueries=0,splitRows=0;
int idat(UL a,int j){return int((a>>(9*j))&511);}
DoubleRare const& sd(){auto key=std::make_pair(b,cnt[2]);auto it=splitdb.find(key);if(it!=splitdb.end())return it->second;auto&z=splitdb[key];int best=1000000000;auto cntm=[](int n){int a=1;for(int j=1;j<=n;j++)a=a*(41+j)/j;return a;};int q=b+cnt[2];
 for(int lb=0;lb<=b;lb++)for(int lc=0;lc<=cnt[2];lc++){if(lb+lc!=(q/2))continue;int rb=b-lb,rc=cnt[2]-lc;int cost=cntm(lb)*cntm(lc);if(cost<best){z.lb=lb;z.lc=lc;z.rb=rb;z.rc=rc;best=cost;}}
 I7 x{};listRare(z.lb,z.lc,0,z.lb,0,0,0,x,0,z.L);listRare(z.rb,z.rc,0,z.rb,0,0,0,x,0,z.H);std::sort(z.H.begin(),z.H.end(),[](R const&a,R const&b){return a.sg<b.sg;});return z;}
ViewR getRare(Sig sg){int q=b+cnt[2];if(q<2){auto const&v=rareBank();auto it=std::lower_bound(v.begin(),v.end(),sg,[](R const&a,Sig t){return a.sg<t;});auto jt=std::upper_bound(it,v.end(),sg,[](Sig t,R const&a){return t<a.sg;});return{v.data()+(it-v.begin()),v.data()+(jt-v.begin())};}
 UL key=((UL)b<<26)|((UL)cnt[2]<<21)|sg;auto pr=cacheRare.find(key);if(pr!=cacheRare.end()){auto&v=pr->second;return v.empty()?ViewR{nullptr,nullptr}:ViewR{v.data(),v.data()+v.size()};}if(rcacheCount>180000||cacheRare.size()>35000){cacheRare.clear();rcacheCount=0;}
 auto&out=cacheRare[key];auto&s=sd();for(auto const&a:s.L){Sig req=a.sg^sg;auto i=std::lower_bound(s.H.begin(),s.H.end(),req,[](R const&a,Sig t){return a.sg<t;});for(;i!=s.H.end()&&i->sg==req;++i){
 if(s.lb&&s.rb&&idat(a.ids,s.lb-1)>idat(i->ids,0))continue;if(s.lc&&s.rc&&idat(a.ids,s.lb+s.lc-1)>idat(i->ids,s.rb))continue;
 unsigned __int128 ids=a.ids|(i->ids<<(9*(s.lb+s.lc)));Sig m=a.mc+i->mc-Sig(0x7777777);
 out.push_back({sg,m,ids});}}
 splitQueries++;splitRows+=out.size();rcacheCount+=out.size();
 return out.empty()?ViewR{nullptr,nullptr}:ViewR{out.data(),out.data()+out.size()};}
