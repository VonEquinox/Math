// Exact refinement through the label stabilizer chain S7>S6>...>1.
// Group bins only compress counts. No invariance of the solution or even the fixed graph is assumed.
#include <bits/stdc++.h>
#ifdef __SSE2__
#include <emmintrin.h>
#endif
using namespace std;using U=uint64_t;int pc(U a){return __builtin_popcountll(a);}const U FULL=(U(1)<<63)-1;
struct Atom{int id,w;array<int,7>a;U h;};struct Bin{int parityGroup=-1;vector<int>atoms,child;vector<unsigned char>cmi,cma,qt;U un=0,in=FULL;};struct Lvl{vector<int> parityCap;vector<Bin>b;vector<U>P;vector<int>de,mxD;vector<vector<int>>kid;vector<int>id;};
vector<Atom>A;vector<int>V,D,order;vector<U>Y;vector<int>yd;array<Lvl,7>L;int g,p,h,stopLevel;long long limit,vis=0,writes=0,baseN=0,parStopped=0;bool partial=false,win=false;array<long long,8>cnt{},allv{},checks{};ofstream out;vector<int>wit;
using Nec=vector<pair<int,int>>;
array<vector<int>,6> axcache;struct Act{alignas(16) array<short,32>fast{};vector<pair<int,int>> par;vector<unsigned char>q;vector<unsigned short>qv;};map<tuple<int,int,int>,vector<Act>>cache;
void setup(){for(int i=1;i<128;i++)if(pc(i)<=3)V.push_back(i);set<U>ys;auto add=[&](U a){if(a&&a!=FULL)ys.insert(a);};
 vector<U>hi;for(int t=1;t<=*max_element(D.begin(),D.end());t++){U m=0;for(int i=0;i<63;i++)if(D[i]>=t)m|=U(1)<<i;add(m);hi.push_back(m);}for(int m=1;m<128;m++)if(pc(m)<=2){U a=0;for(int i=0;i<63;i++)if(pc(V[i]&m)&1)a|=U(1)<<i;for(U y:hi){add(a&y);add((~a)&y);}}for(U a:ys){Y.push_back(a);int s=0;for(U v=a;v;v&=v-1)s+=D[__builtin_ctzll(v)];yd.push_back(s);}
 int fm=0;for(int l=0;l<=6;l++){auto&o=L[l];map<pair<int,int>,int>pts;
  for(int i=0;i<63;i++){auto x=make_pair(pc(V[i]),V[i]&fm);if(!pts.count(x))pts[x]=o.P.size(),o.P.push_back(0);o.P[pts[x]]|=U(1)<<i;}for(U m:o.P){int de=0,ma=0;for(U v=m;v;v&=v-1){int a=D[__builtin_ctzll(v)];de+=a;ma=max(ma,a);}o.de.push_back(de);o.mxD.push_back(ma);}
  map<array<int,7>,int>ids;o.id.resize(A.size());for(int i=0;i<A.size();i++){array<int,7>k;for(int j=0;j<7;j++)k[j]=A[i].a[order[j]];sort(k.begin()+l,k.end());if(!ids.count(k))ids[k]=o.b.size(),o.b.emplace_back();int j=ids[k];o.id[i]=j;o.b[j].atoms.push_back(i);o.b[j].un|=A[i].h;o.b[j].in&=A[i].h;}
  map<set<int>,int> PG; set<int>coveredG;
  for(auto&b:o.b){set<int>gg;
   for(int id:b.atoms){int gm=0;for(int t=0;t<7;t++)if(A[id].a[t]%2)gm|=1<<t;assert(pc(gm)==4||pc(gm)==6);gg.insert(gm);}
   if(!PG.count(gg)){int j=PG.size();PG[gg]=j;o.parityCap.push_back(2*gg.size());
    for(int gm:gg)assert(coveredG.insert(gm).second);}
   b.parityGroup=PG[gg];
  }
  assert(coveredG.size()==42);
  for(auto&b:o.b){U a=A[b.atoms[0]].h;for(U s:o.P){int z=pc(a&s);for(int i:b.atoms)assert(pc(A[i].h&s)==z);b.qt.push_back(z);}for(U y:Y){int mi=63,mx=0;for(int i:b.atoms){int c=pc(A[i].h&y);mi=min(mi,c);mx=max(mx,c);}b.cmi.push_back(mi);b.cma.push_back(mx);}}
  if(l){for(auto&b:L[l-1].b){set<int>s;for(int i:b.atoms)s.insert(o.id[i]);b.child.assign(s.begin(),s.end());}for(U v:L[l-1].P){L[l-1].kid.emplace_back();for(int j=0;j<o.P.size();j++)if(v&o.P[j]){assert((v&o.P[j])==o.P[j]);L[l-1].kid.back().push_back(j);}assert(L[l-1].kid.back().size()<=2);}}if(l<6)fm|=1<<order[l];}}
void fastinit(){for(int l=0;l<6;l++){auto&o=L[l];auto&nx=L[l+1];for(auto&vv:o.kid){if(vv.size()==1)continue;assert(vv.size()==2);int a=vv[0],b=vv[1];if(pc(nx.P[b])<pc(nx.P[a]))swap(a,b);axcache[l].push_back(a);}assert(axcache[l].size()<=32);}}
struct Box{alignas(16) array<short,32>low{},up{};int chunks;
 bool hit(const Act &a)const{
#ifdef __SSE2__
  for(int i=0;i<chunks;i++){auto x=_mm_load_si128((const __m128i*)(a.fast.data()+8*i));auto l=_mm_load_si128((const __m128i*)(low.data()+8*i));auto h=_mm_load_si128((const __m128i*)(up.data()+8*i));if(_mm_movemask_epi8(_mm_or_si128(_mm_cmpgt_epi16(l,x),_mm_cmpgt_epi16(x,h))))return false;}return true;
#else
  for(int j=0;j<8*chunks;j++)if(a.fast[j]<low[j]||a.fast[j]>up[j])return false;return true;
#endif
 }};
const vector<Act>&options(int l,int bin,int q){auto key=make_tuple(l,bin,q);auto it=cache.find(key);if(it!=cache.end())return it->second;auto&arr=cache[key];auto &ids=L[l].b[bin].child;Act op;op.q.resize(ids.size());auto f=[&](auto&&r,int j,int n)->void{if(j==ids.size()-1){op.q[j]=n;op.par.clear();
    for(int a=0;a<ids.size();a++)if(op.q[a]){int z=L[l+1].b[ids[a]].parityGroup,q0=op.q[a];
     auto jt=find_if(op.par.begin(),op.par.end(),[z](auto v){return v.first==z;});
     if(jt==op.par.end())op.par.emplace_back(z,q0);else jt->second+=q0;
    }
    for(auto [z,ng]:op.par)if(ng>L[l+1].parityCap[z])return;
    op.qv.assign(L[l+1].P.size(),0);for(int a=0;a<ids.size();a++)for(int u=0;u<op.qv.size();u++)op.qv[u]+=op.q[a]*L[l+1].b[ids[a]].qt[u];for(int z=0;z<axcache[l].size();z++)op.fast[z]=op.qv[axcache[l][z]];arr.push_back(op);return;}for(int i=0;i<=n;i++){op.q[j]=i;r(r,j+1,n-i);}};f(f,0,q);return arr;}
struct IdRange{vector<int> start,ids;};map<tuple<int,int,int,int>,IdRange> IX;
const IdRange& indexof(int l,int j,int q,int axis){
 auto k=make_tuple(l,j,q,axis);auto it=IX.find(k);if(it!=IX.end())return it->second;
 auto&out=IX[k];auto&ops=options(l,j,q);int m=0;for(auto&o:ops)m=max(m,int(o.qv[axis]));
 out.start.assign(m+2,0);for(auto&o:ops)out.start[o.qv[axis]+1]++;
 partial_sum(out.start.begin(),out.start.end(),out.start.begin());
 auto at=out.start;out.ids.resize(ops.size());for(int i=0;i<ops.size();i++)out.ids[at[ops[i].qv[axis]]++]=i;
 return out;
}
bool viable(int l,Nec const&sel,vector<int>&cm){auto&o=L[l];cm.assign(o.P.size(),0);int force[63]={},avail[63]={},par[64]={};for(auto[j,n]:sel){auto&b=o.b[j];int z=b.parityGroup;par[z]+=n;if(par[z]>o.parityCap[z]){parStopped++;return false;}for(int c=0;c<cm.size();c++)cm[c]+=n*b.qt[c];for(int c=0;c<o.P.size();c++)if(b.un&o.P[c])avail[c]+=n;if(l>=2)for(int c=0;c<o.P.size();c++)if((b.in&o.P[c])==o.P[c])force[c]+=n;}
 for(int i=0;i<cm.size();i++)if(cm[i]<o.de[i]||avail[i]<o.mxD[i])return false;
 if(l>=2){for(int c=0;c<o.P.size();c++){int mv=0;for(U s=o.P[c];s;s&=s-1)mv+=max(force[c],D[__builtin_ctzll(s)]);if(mv>cm[c])return false;}}
 for(int r=0;r<Y.size();r++){int ma=0;for(auto[j,n]:sel)ma+=n*o.b[j].cma[r];if(ma<yd[r])return false;}
 return true;}
void run(int l,Nec const&sel){if(win)return;if(++vis%500000==0){cout<<"progress base "<<baseN<<" vis "<<vis<<" pass ";for(auto x:cnt)cout<<x<<" ";cout<<endl;}if(vis>limit){partial=true;return;}allv[l]++;vector<int>cm;if(!viable(l,sel,cm))return;cnt[l]++;
 if(l==stopLevel){writes++;if(out.is_open()){out<<g<<' '<<writes-1<<' '<<sel.size();for(auto[j,q]:sel)out<<' '<<j<<' '<<q<<' '<<L[l].b[j].atoms.size();for(auto[j,q]:sel)for(int a:L[l].b[j].atoms)out<<' '<<A[a].id;out<<'\n';}if(l==6){win=true;for(auto[j,q]:sel)for(int k=0;k<q;k++)wit.push_back(A[L[l].b[j].atoms[0]].id);}return;}
 auto&o=L[l];auto&nx=L[l+1];vector<int>axis,lo,hi;for(int i=0;i<o.P.size();i++){auto&vv=o.kid[i];if(vv.size()==1)continue;int a=vv[0],b=vv[1];if(pc(nx.P[b])<pc(nx.P[a]))swap(a,b);axis.push_back(a);lo.push_back(nx.de[a]);hi.push_back(cm[i]-nx.de[b]);}
 int s=sel.size(),n=axis.size();vector<int>rr(s);iota(rr.begin(),rr.end(),0);sort(rr.begin(),rr.end(),[&](int i,int j){return options(l,sel[i].first,sel[i].second).size()<options(l,sel[j].first,sel[j].second).size();});vector<vector<int>>sn(s+1,vector<int>(n)),sx=sn;
 for(int t=s-1;t>=0;t--){sn[t]=sn[t+1];sx[t]=sx[t+1];auto [j,q]=sel[rr[t]];auto&ch=o.b[j].child;for(int r=0;r<n;r++){int mi=63,ma=-1;for(int k:ch){int z=nx.b[k].qt[axis[r]];mi=min(mi,z);ma=max(ma,z);}sn[t][r]+=q*mi;sx[t][r]+=q*ma;}}
 vector<vector<IdRange const*>> ind(s);
 vector<vector<Act>const*> ov(s);
 for(int t=0;t<s;t++){auto [j,q]=sel[rr[t]];auto&os=options(l,j,q);ov[t]=&os;
  if(os.size()>=9){for(int a:axis)ind[t].push_back(&indexof(l,j,q,a));}}
 vector<int>v(n);int usage[64]={};Nec below;auto f=[&](auto&&rec,int t)->void{if(win||partial)return;if(t==0)for(int r=0;r<n;r++)if(v[r]+sn[t][r]>hi[r]||v[r]+sx[t][r]<lo[r])return;
 if(t==s){run(l+1,below);return;}auto [j,q]=sel[rr[t]];auto&ch=o.b[j].child;auto const&ops=*ov[t];int best=ops.size(),loi=0;IdRange const* selected=nullptr;
 if(!ind[t].empty()){for(int r=0;r<n;r++){int low=lo[r]-v[r]-sx[t+1][r],upp=hi[r]-v[r]-sn[t+1][r];
  auto*gr=ind[t][r];int m=gr->start.size()-2;if(upp<0||low>m)return;low=max(0,low);upp=min(m,upp);if(low>upp)return;
  int a=gr->start[low],b=gr->start[upp+1];if(a==b)return;
  if(b-a<best){best=b-a;loi=a;selected=gr;}}}
 Box box;box.chunks=(n+7)/8;for(int r=0;r<n;r++){int a=lo[r]-v[r]-sx[t+1][r],b=hi[r]-v[r]-sn[t+1][r];assert(abs(a)<10000&&abs(b)<10000);box.low[r]=a;box.up[r]=b;}
 for(int zz=0;zz<best;zz++){auto&op=ops[selected?selected->ids[loi+zz]:zz];checks[l]++;if(!box.hit(op))continue;bool feasible=true;
    for(auto [v,nv]:op.par)if(usage[v]+nv>nx.parityCap[v])feasible=false;
    if(!feasible){parStopped++;continue;}
    for(auto [v,nv]:op.par)usage[v]+=nv;
    int sz=below.size();for(int z=0;z<ch.size();z++)if(op.q[z])below.emplace_back(ch[z],op.q[z]);for(int r=0;r<n;r++)v[r]+=op.fast[r];rec(rec,t+1);for(int r=0;r<n;r++)v[r]-=op.fast[r];below.resize(sz);for(auto [v,nv]:op.par)usage[v]-=nv;if(win||partial)return;}};f(f,0);}
int main(int ac,char**av){ifstream f(av[1]);stopLevel=atoi(av[2]);limit=atoll(av[3]);if(ac>4&&string(av[4])!="-")out.open(av[4]);int N;f>>g>>p>>h>>N;assert(p>=10&&p<=13);order.resize(7);for(int&i:order)f>>i;D.resize(63);for(int&i:D)f>>i;for(int k=0;k<N;k++){Atom t;f>>t.id>>t.w;for(int&i:t.a)f>>i;f>>t.h;A.push_back(t);}assert(N==1946);setup();fastinit();cout<<g<<" split levels";for(auto&o:L)cout<<" ["<<o.b.size()<<","<<o.P.size()<<"]";cout<<" tests "<<Y.size()<<endl;Nec sel;auto start=[&](auto&&r,int j,int rem,int bad)->void{if(win||partial)return;if(j==L[0].b.size()){if(!rem){baseN++;run(0,sel);}return;}auto&b=L[0].b[j];int cb=(A[b.atoms[0]].w!=60);for(int n=0;n<=min(rem,cb?1-bad:rem);n++){if(n)sel.emplace_back(j,n);r(r,j+1,rem-n,bad+n*cb);if(n)sel.pop_back();}};start(start,0,h,0);cout<<"base "<<baseN<<" visited "<<vis<<"; by depth";for(int i=0;i<=stopLevel;i++)cout<<" ["<<allv[i]<<","<<cnt[i]<<","<<checks[i]<<"]";cout<<" parity-cap-prunes "<<parStopped<<" cap-open "<<partial<<" buckets "<<writes<<endl;if(win){cout<<"WITNESS";for(auto j:wit)cout<<' '<<j;cout<<endl;}}
