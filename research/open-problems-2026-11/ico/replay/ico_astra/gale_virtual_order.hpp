// Uniform chart, all true anchor edges have positive weights. Every real target test plane
// imposes simultaneous difference order on *all* their potential endpoints, including edges
// not designated for a target vertex (their target images lie in their forced target face).
// We use exact precomputed signs only. Test using a subset of planes cannot overexclude.
bool voOn=false,voPrint=false;long long voChecks=0,voBad=0,voCuts=0,voVirtual=0;
struct VSign{M ge=0,gt=0,le=0,lt=0;};map<M,VSign>voCache;vector<pair<M,M>>voPlanes;VSign voAt[32];
const VSign&vos(M F0){auto q=voCache.find(F0);if(q!=voCache.end())return q->second;VSign a;for(int j=0;j<voPlanes.size();j++){auto[p,m]=voPlanes[j];M w=bit(j);if(!(F0&m))a.ge|=w;if(!(F0&~p))a.gt|=w;if(!(F0&p))a.le|=w;if(!(F0&~m))a.lt|=w;}return voCache.emplace(F0,a).first->second;}
void voRead(){ifstream z(string("/tmp/ico_signplanes")+to_string(n)+".dat");int x,N0;z>>x>>N0;assert(x==n);vector<pair<M,M>>p;for(int i=0;i<N0;i++){M a,b;z>>a>>b;if(a<b&&a&&b)p.push_back({a,b});}assert(z);sort(p.begin(),p.end(),[&](auto x,auto y){M a=x.first,b=x.second,c=y.first,d=y.second;int k=min(sz(a),sz(b)),l=min(sz(c),sz(d));int s1=4*k+(n-sz(a|b)),s2=4*l+(n-sz(c|d));if(s1!=s2)return s1>s2;uint64_t h1=(a*1000000007UL+b)*11400714819323198485UL,h2=(c*1000000007UL+d)*11400714819323198485UL;return h1<h2;});
 p.resize(min(64,(int)p.size()));voPlanes=move(p);voCache.clear();for(int j=0;j<n;j++)voAt[j]=vos(bit(j));}
struct VOG{vector<array<int,3>>e;int nv;};vector<VOG>vogs;
void voSetup(){voChecks=voBad=voCuts=voVirtual=0;vogs.clear();for(auto &G:arGraphs){VOG g;int nv=0,ids[11],ex[11];fill(ids,ids+11,-1);fill(ex,ex+11,-1);for(auto[a,b,s]:G.edges){if(ids[a]<0)ids[a]=nv++;if(ids[b]<0)ids[b]=nv++;g.e.push_back({ids[a],ids[b],s});}
 for(int v=0;v<nv;v++){if(ex[v]!=-1)continue;ex[v]=0;bool ch;do{ch=false;for(auto[a,b,s]:g.e){if(ex[a]==-1&&ex[b]!=-1){ex[a]=1-ex[b];ch=true;}if(ex[b]==-1&&ex[a]!=-1){ex[b]=1-ex[a];ch=true;}}}while(ch);}
 for(auto&e:g.e){assert(ex[e[0]]!=ex[e[1]]);if(ex[e[0]])swap(e[0],e[1]);}g.nv=nv;vogs.push_back(move(g));}}
bool voTest(int cur){for(int gi:arByCode[cur]){VOG &G=vogs[gi];if(G.e.size()<=3)continue;int nn=G.nv,count=0;int dgs[11]={},par[11];iota(par,par+11,0);auto rt=[&](auto&&self,int x)->int{return x==par[x]?x:par[x]=self(self,par[x]);};bool cyc=false,virt=false;M reach[11][11]{},strict[11][11]{};
 for(auto[a,b,s]:G.e){M fm=facImg[s];if(fm==bit(n)-1)continue;const auto &v=vos(fm);if(!(v.ge|v.le))continue;if(srcImage[s]<0)virt=true;int f=rt(rt,a),k=rt(rt,b);if(f==k)cyc=true;else par[f]=k;dgs[a]++;dgs[b]++;count++;reach[a][b]=v.ge;strict[a][b]=v.gt;reach[b][a]=v.le;strict[b][a]=v.lt;}
 if(count<3)continue;voChecks++;for(int k=0;k<nn;k++)if(dgs[k]>1)for(int a=0;a<nn;a++)if(a!=k&&reach[a][k]){M ag=reach[a][k],as=strict[a][k];for(int b=0;b<nn;b++)if(b!=k){strict[a][b]|=(ag&strict[k][b])|(as&reach[k][b]);reach[a][b]|=ag&reach[k][b];}}
 if(cyc){for(int a=0;a<nn;a++)if(strict[a][a]){voBad++;if(virt)voVirtual++;if(!voPrint){voPrint=true;cerr<<"strict order cycle in true anchor "<<gi<<", plane "<<__builtin_ctzll(strict[a][a])<<", instance "<<typeNow<<", assigned:";for(int j=0;j<n;j++)if(chosen[j]>=0)cerr<<j<<":"<<c[chosen[j]]<<",";cerr<<endl;}return false;}}
 for(auto[a,b,s]:G.e){if(srcImage[s]>=0||!dgs[a]||!dgs[b])continue;M ag=reach[a][b],as=strict[a][b],bg=reach[b][a],bs=strict[b][a];if(!(ag|bg))continue;M z=allowed[s];while(z){int t=__builtin_ctzll(z);z&=z-1;auto&d=voAt[t];if((ag&d.lt)||(as&d.le)||(bg&d.gt)||(bs&d.ge)){allowed[s]&=~bit(t);voCuts++;}}}
 }return true;}
