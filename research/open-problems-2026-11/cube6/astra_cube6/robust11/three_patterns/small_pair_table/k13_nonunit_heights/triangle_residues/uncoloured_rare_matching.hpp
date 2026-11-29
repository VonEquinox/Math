// Marked support Z=(311 or 221) is true but not yet typed. For all compatible true 41+32 signal/marginal, zero labels of the as-yet uncoloured 221 are forced. Do an exact incidence matching into the Z triple pool; enumerate only the resulting colourings.
namespace Uncolored{
using Sig=uint32_t;using U=uint64_t;long long tries=0,miss=0,oldcolour=0,elig=0,lists=0;std::vector<int>sl[7],seq;std::vector<unsigned>quota;std::unordered_set<U>codes;std::unordered_set<Sig> seen;
void assign(size_t k,int lo,U key){if(k==seq.size()){codes.insert(key);return;}int i=seq[k];for(int v:sl[i]){if(v<lo||quota[v]==0)continue;quota[v]--;assign(k+1,k+1<seq.size()&&seq[k+1]==i?v:0,key+(U(1)<<(4*v)));quota[v]++;}}
bool colors(std::vector<int>const&G){if(!Fixm::active()||b+cnt[2]>4||zdc.size()>15||cnt[4]>=15)return false;tries++;Switch::setup();I7 pd{},baseM{};int sum=0;
 for(int i=0;i<7;i++){int a=tdeg[i]+aa[i]+C0;pd[i]=(a%5+5)%5;baseM[i]=(pd[i]-a)/5;sum+=pd[i];}if(sum!=2*P||*std::max_element(pd.begin(),pd.end())>P){miss++;return true;}
 auto it=Switch::pg[P].find(Switch::code(pd));if(it==Switch::pg[P].end()){miss++;return true;}auto const&B=JointSwitch::bank(b,cnt[2]);codes.clear();seen.clear();for(auto&v:sl)v.clear();quota.clear();
 for(int j=0;j<zdc.size();j++){quota.push_back(zdc[j].num);for(int i:tc[zdc[j].t])sl[i].push_back(j);}
 for(auto [act,odd]:it->second)for(int q=0;q<21;q++){if((act>>q)&1)continue;I7 u=baseM;for(int i:edgeP[q])u[i]-=(k-h)/5;Sig trg=Switch::base^odd^(((k-h)%2)?Sig(1)<<q:0);
  auto lb=std::lower_bound(B.begin(),B.end(),U(trg)<<28),rb=std::lower_bound(lb,B.end(),U(trg+1)<<28);
  for(;lb!=rb;lb++){I7 e{};int tot=0;bool ok=true;for(int i=0;i<7;i++){int v=u[i]+7-int(*lb>>(4*i)&15);if(v<0||v%2){ok=false;break;}e[i]=v/2;tot+=e[i];}if(!ok||tot!=cnt[4])continue;
   Sig ke=Switch::code(e);if(!seen.insert(ke).second)continue;lists++;seq.clear();std::vector<int> order(7);std::iota(order.begin(),order.end(),0);std::sort(order.begin(),order.end(),[&](int i,int j){return sl[i].size()<sl[j].size()||(sl[i].size()==sl[j].size()&&i<j);});for(int i:order)for(int a=0;a<e[i];a++)seq.push_back(i);assign(0,0,0);
  }}
 if(codes.empty()){miss++;return true;}elig+=codes.size();
 for(U co:codes){if(got)break;MT.clear();TS.clear();for(int j=0;j<zdc.size();j++){int ne=(co>>(4*j))&15;assert(ne<=zdc[j].num);for(int a=0;a<zdc[j].num;a++){MT.push_back(a<ne?4:3);TS.push_back(zdc[j].t);}}coloured++;allmarked(G);}MT.clear();TS.clear();return true;}
}
