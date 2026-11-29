// Exact projection before choosing any genuine 221 or 32 orientation and any genuine 311 row. Seven masks, no symmetry of the solution. All four #41+#32<=4 cases in surviving T13.
namespace JointSwitch{
using W=uint32_t;using U=uint64_t;std::map<std::pair<int,int>,std::vector<U>> cache;long long asks=0,killed=0,signhit=0,porthit=0;
U pack(I7 const&v){U x=0;for(int i=0;i<7;i++){assert(v[i]>=-7&&v[i]<=8);x|=U(7+v[i])<<(4*i);}return x;}
void gen(int bb,int cc,int ty,int count,int lo,W s,I7&deg,std::vector<U>&o){if(count==0){if(!ty){gen(bb,cc,1,cc,0,s,deg,o);return;}o.push_back((U(s)<<28)|pack(deg));return;}
 for(int r=lo;r<42;r++){int i=r/6,j=r%6;j+=(j>=i);W pay=ty?(W(1)<<ep[i][j]):Switch::pay[i][j];deg[i]++;if(ty)deg[j]--;gen(bb,cc,ty,count-1,r,s^pay,deg,o);deg[i]--;if(ty)deg[j]++;}}
auto const& bank(int b0,int c){auto key=std::make_pair(b0,c);auto it=cache.find(key);if(it!=cache.end())return it->second;auto&v=cache[key];I7 dg{};gen(b0,c,0,b0,0,0,dg,v);std::sort(v.begin(),v.end());v.erase(std::unique(v.begin(),v.end()),v.end());return v;}
bool ok(){if(!Fixm::active()||b+cnt[2]>4)return true;asks++;if(!HHall::valid){killed++;return false;}auto*ps=&Switch::pg[P];auto it=ps->find(Switch::code(HHall::pdeg));if(it==ps->end()){killed++;return false;}auto const&B=bank(b,cnt[2]);
 for(int q:HHall::fixedQ){I7 u=HHall::baseM;for(int i:edgeP[q])u[i]-=(k-h)/5;
  for(auto [act,odd]:it->second){if((act>>q)&1)continue;W dst=Switch::base^odd^(((k-h)%2)?(W(1)<<q):0u);auto v=std::lower_bound(B.begin(),B.end(),U(dst)<<28),en=std::lower_bound(v,B.end(),U(dst+1)<<28);
   for(;v!=en;v++){signhit++;I7 e{};int sum=0;bool yes=true;for(int i=0;i<7;i++){int d=u[i]+7-int((*v>>(4*i))&15);if(d<0||d%2){yes=false;break;}e[i]=d/2;sum+=e[i];}if(!yes||sum!=cnt[4])continue;porthit++;
   for(auto [ms,w]:HHall::unions[0]){int room=0;for(unsigned m=ms;m;m&=m-1)room+=e[__builtin_ctz(m)];if(room<w){yes=false;break;}}if(yes)return true;}
  }}killed++;return false;}
}
