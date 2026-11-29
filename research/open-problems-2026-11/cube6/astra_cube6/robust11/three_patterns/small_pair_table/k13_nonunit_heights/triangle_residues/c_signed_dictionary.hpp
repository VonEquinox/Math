// Precompute all true multisets of ordered 32 +/- rows by their full divergence, not a modular proxy.
namespace CDict{
using U=uint32_t;using L=std::vector<U>;std::unordered_map<U,L> dict[5];bool ready[5]{},active;std::unordered_set<U> paths[5];long long calls=0,pass=0,keys=0,joins=0,raws=0,killed=0;U prefix;int begin,cc;I7 Vol{},need{};static U pow43[5]={1,43,1849,79507,3418801};
U encode(I7 const&d,int c){U x=0;for(int i=0;i<7;i++){if(d[i]<-c||d[i]>c)return ~U(0);x|=(U)(d[i]+c)<<(4*i);}return x;}
void complete_(int left,int lower,U p,I7&v,int c){if(!left){dict[c][encode(v,c)].push_back(p);return;}for(int j=lower;j<fam[2].size();j++){int r=fam[2][j];for(int i=0;i<7;i++)v[i]+=(rr[r].c[i]==-2)-(rr[r].c[i]==-1);complete_(left-1,j,p*43+j+1,v,c);for(int i=0;i<7;i++)v[i]-=(rr[r].c[i]==-2)-(rr[r].c[i]==-1);}}
void query(int idx,int rem){if(idx==7){if(rem)return;auto it=dict[cc].find(encode(need,cc));keys++;if(it==dict[cc].end())return;for(U x:it->second){joins++;for(int j=cc;j>=1;j--,x/=43)paths[j].insert(x);}return;}int lo=std::max(0,Vol[idx]-cc),hi=std::min(rem,Vol[idx]+cc);for(int n=lo;n<=hi;n++){need[idx]=Vol[idx]-n;query(idx+1,rem-n);}}
bool prepare(int at){cc=cnt[2];active=Fixm::active()&&cc>0&&cc<=3&&b<=8;if(!active)return true;calls++;begin=at;prefix=0;assert(at+cc<=(int)hh.size());for(int j=0;j<cc;j++)assert(hh[at+j]==2);
 if(!ready[cc]){I7 v{};complete_(cc,0,0,v,cc);ready[cc]=true;}
 for(int i=0;i<=cc;i++)paths[i].clear();I7 r{},v{};int sum=0;for(int i=0;i<7;i++){int h0=C0+aa[i]+tdeg[i];r[i]=(h0%5+5)%5;if(r[i]>P)return false;sum+=r[i];v[i]=(r[i]-h0)/5-2*nE[i];}
 if(sum!=2*P)return false;for(int f=0;f<21;f++){int u=edgeP[f][0],w=edgeP[f][1];if(r[u]+r[w]>P)continue;Vol=v;Vol[u]-=(k-h)/5;Vol[w]-=(k-h)/5;if(std::accumulate(Vol.begin(),Vol.end(),0)!=b)continue;bool ok=true;for(int n:Vol)if(n< -cc||n>b+cc)ok=false;if(ok)query(0,b);}
 if(paths[cc].empty())return false;pass++;return true;}
}
