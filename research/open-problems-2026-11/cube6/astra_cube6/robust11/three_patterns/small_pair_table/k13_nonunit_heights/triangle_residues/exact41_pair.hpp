// Exact F3 physical pair-edge projection for prescribed degrees of the b=41 rows.
// For a fixed undirected multigraph every occurrence has a true (-3,0) or (0,-3) orientation.
// A repeated edge is sorted by orientation only inside that edge.
namespace Tight41{
using PJoint::C3; using ull=unsigned long long;
std::unordered_map<unsigned,std::vector<C3>> store;
C3 rho[21][2];int idx[7][7];bool ready=false;long long tests=0,pass=0;
inline ull enc(C3 x){return (ull(x.x)<<21)|x.y;}
void prep(){if(ready)return;ready=true;for(int e=0;e<21;e++){int i=edgeP[e][0],j=edgeP[e][1];idx[i][j]=idx[j][i]=e;int found=0;for(int r:fam[1]){auto c=rr[r].c;if((c[i]==-3&&c[j]==0)||(c[j]==-3&&c[i]==0)){rho[e][c[j]==-3]=PJoint::row[r];found++;}}assert(found==2);}}
const std::vector<C3>& possibilities(I7 m){unsigned key=0;for(int i=0;i<7;i++)key|=unsigned(m[i])<<(4*i);auto it=store.find(key);if(it!=store.end())return it->second;
 std::vector<C3> cells;std::vector<int> edges;
 auto orient=[&](auto&&self,int j,C3 v)->void{if(j==edges.size()){cells.push_back(v);return;}int q=j+1;while(q<edges.size()&&edges[q]==edges[j])q++;for(int n=0;n<=q-j;n++){auto p=v;for(int h=0;h<q-j;h++)p=PJoint::plus(p,rho[edges[j]][h<n]);self(self,q,p);}};
 auto graph=[&](auto&&self,int i,int j)->void{while(i<7&&!m[i]){i++;j=i+1;}if(i==7){orient(orient,0,{});return;}for(int q=j;q<7;q++)if(m[q]){m[i]--;m[q]--;edges.push_back(idx[i][q]);self(self,i,q);edges.pop_back();m[i]++;m[q]++;}};graph(graph,0,1);
 std::sort(cells.begin(),cells.end(),[](auto x,auto y){return enc(x)<enc(y);});cells.erase(std::unique(cells.begin(),cells.end(),[](auto x,auto y){return enc(x)==enc(y);}),cells.end());return store.emplace(key,std::move(cells)).first->second;}
bool ok(C3 v){prep();tests++;const int delta=(h-k+99)%3;assert(delta>=0&&delta<3);auto &rows=possibilities(PJoint::actualdeg);for(auto c:rows){auto rem=PJoint::plus(v,c);int counts[3]={21-__builtin_popcount(rem.x)-__builtin_popcount(rem.y),__builtin_popcount(rem.x),__builtin_popcount(rem.y)};for(int j=0;j<3;j++){int m=counts[(j+1)%3]+2*counts[(j+2)%3];if(counts[(j+delta)%3]>0&&m<=P+delta&&(P+delta-m)%3==0){pass++;return true;}}}return false;}
bool test(std::vector<int>const&D,std::vector<int>const&H,std::vector<int>const&O){if(b>4)return PJoint::test(D,H,O);C3 v=PJoint::price;for(auto const*L:{&D,&H,&O})for(int r:*L)v=PJoint::plus(v,PJoint::row[r]);return ok(v);}
}
