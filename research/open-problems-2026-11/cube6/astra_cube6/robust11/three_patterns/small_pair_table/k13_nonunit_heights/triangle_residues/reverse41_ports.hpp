// First fix actual 5/32 and the seven multiplicities u of large (-2) 311 owners.
// Because 2o = C+w+U+u mod3, 41 degrees are now a tiny residue lifting problem.
namespace R41{
struct Item{C3 c;std::array<short,10> rows{};};
static std::unordered_map<unsigned,std::vector<Item>> cache;short rr41[21][2];bool prepared=false;
void prepare(){if(prepared)return;prepared=true;for(int e=0;e<21;e++)for(int r:fam[1]){int i=edgeP[e][0],j=edgeP[e][1];if((rr[r].c[i]==-3&&rr[r].c[j]==0)||(rr[r].c[j]==-3&&rr[r].c[i]==0))rr41[e][rr[r].c[j]==-3]=r;}}
const std::vector<Item>& get(I7 m){unsigned key=0;for(int i=0;i<7;i++)key|=unsigned(m[i])<<(4*i);auto it=cache.find(key);if(it!=cache.end())return it->second;std::vector<Item> out;std::vector<int> es;Item Q{};
 auto orient=[&](auto&&self,int j,C3 v)->void{if(j==es.size()){Q.c=v;out.push_back(Q);return;}int e=es[j],q=j+1;while(q<es.size()&&es[q]==e)q++;for(int cnt=0;cnt<=q-j;cnt++){auto w=v;for(int a=j;a<q;a++){int r=rr41[e][a-j<cnt];Q.rows[a]=r;w=PJoint::plus(w,PJoint::row[r]);}self(self,q,w);}};
 auto graph=[&](auto&&self,int i,int lo)->void{while(i<7&&!m[i]){i++;lo=i+1;}if(i==7){orient(orient,0,{});return;}for(int j=lo;j<7;j++)if(m[j]){m[i]--;m[j]--;es.push_back(ep[i][j]);self(self,i,j);es.pop_back();m[i]++;m[j]++;}};graph(graph,0,1);return cache.emplace(key,std::move(out)).first->second;}
I7 oMin;long long oplans=0;
void oset(int i,int left,C3 v){if(got)return;if(i==7){if(left)return;auto &q=get(oi);oplans++;int old=rows.size();for(auto &p:q){auto w=PJoint::plus(v,p.c);if(!quota(w,2*cnt[3]+cnt[4]))continue;for(int j=0;j<b;j++)rows.push_back(p.rows[j]);forty++;dpart(0,0,w);rows.resize(old);if(got)return;}return;}
 for(int t=oMin[i];t<=min(left,b);t+=3){oi[i]=t;oset(i+1,left-t,v);}}
void ufirst(int i,int left,C3 v){if(got)return;if(i==7){if(left)return;du++;int C=13*k-8*z-3*cnt[5]+2*b+cnt[3]-4*cnt[4];int s=0;for(int j=0;j<7;j++){oMin[j]=((2*(C+wi[j]+extra[j]+ui[j]))%3+3)%3;if(oMin[j]>b)return;s+=oMin[j];}if(s>2*b||(2*b-s)%3)return;
 dqueue.clear();std::vector<std::pair<int,int>> ord;for(int j=0;j<7;j++)if(ui[j]){int n=0;for(auto&a:dv[j])n+=rem[a.t]>0;ord.push_back({n-ui[j],j});}sort(ord.begin(),ord.end());for(auto[p,j]:ord)for(int c=0;c<ui[j];c++)dqueue.push_back(j);oset(0,2*b,v);return;}for(int a=0;a<=min(left,wi[i]);a++){ui[i]=a;ufirst(i+1,left-a,PJoint::plus(v,PJoint::starm[i][a]));}}
void run(C3 v){assert(b<=10);prepare();ufirst(0,cnt[3],v);}
}
