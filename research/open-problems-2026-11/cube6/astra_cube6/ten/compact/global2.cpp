// Exact refinement through the label stabilizer chain S7>S6>...>1.
// Group bins only compress counts. No invariance of the solution or even the fixed graph is assumed.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U a){return __builtin_popcountll(a);}const U FULL=(U(1)<<63)-1;
struct Atom{int fam=-1;int id,w;array<int,7>a;U h;};struct Bin{int type=-1,forcedGamma=0;vector<int>atoms,child;vector<unsigned char>cmi,cma,qt;U un=0,in=FULL;};struct Lvl{vector<Bin>b;vector<U>P;vector<int>de,mxD;vector<vector<int>>kid;vector<int>id;};
vector<Atom>A;vector<int>V,D,order,reservePlan;int singletonSur=0;U singleMask=0;vector<U>Y;vector<int>yd;array<Lvl,7>L;int g,p,h,stopLevel;long long limit,vis=0,writes=0,baseN=0;bool partial=false,win=false;array<long long,8>cnt{},allv{},checks{};ofstream out;vector<int>wit;
using Nec=vector<pair<int,int>>;
struct Act{vector<unsigned char>q;vector<unsigned short>qv;};map<tuple<int,int,int>,vector<Act>>cache;
void setup(){for(int i=1;i<128;i++)if(pc(i)<=3){if(pc(i)==1)singleMask|=U(1)<<V.size();V.push_back(i);}set<U>ys;auto add=[&](U a){if(a&&a!=FULL)ys.insert(a);};
 vector<U>hi;for(int t=1;t<=*max_element(D.begin(),D.end());t++){U m=0;for(int i=0;i<63;i++)if(D[i]>=t)m|=U(1)<<i;add(m);hi.push_back(m);}for(int m=1;m<128;m++)if(pc(m)<=2){U a=0;for(int i=0;i<63;i++)if(pc(V[i]&m)&1)a|=U(1)<<i;for(U y:hi){add(a&y);add((~a)&y);}}for(U a:ys){Y.push_back(a);int s=0;for(U v=a;v;v&=v-1)s+=D[__builtin_ctzll(v)];yd.push_back(s);}
 int fm=0;for(int l=0;l<=6;l++){auto&o=L[l];map<pair<int,int>,int>pts;
  for(int i=0;i<63;i++){auto x=make_pair(pc(V[i]),V[i]&fm);if(!pts.count(x))pts[x]=o.P.size(),o.P.push_back(0);o.P[pts[x]]|=U(1)<<i;}for(U m:o.P){int de=0,ma=0;for(U v=m;v;v&=v-1){int a=D[__builtin_ctzll(v)];de+=a;ma=max(ma,a);}o.de.push_back(de);o.mxD.push_back(ma);}
  map<array<int,7>,int>ids;o.id.resize(A.size());for(int i=0;i<A.size();i++){array<int,7>k;for(int j=0;j<7;j++)k[j]=A[i].a[order[j]];sort(k.begin()+l,k.end());if(!ids.count(k))ids[k]=o.b.size(),o.b.emplace_back();int j=ids[k];o.id[i]=j;o.b[j].atoms.push_back(i);o.b[j].un|=A[i].h;o.b[j].in&=A[i].h;}
  for(auto&b:o.b){U a=A[b.atoms[0]].h;int ga=-1;b.type=A[b.atoms[0]].fam;for(int k:b.atoms){assert(A[k].fam==b.type);int gm=0;for(int i=0;i<7;i++)if(A[k].a[i]%2)gm|=1<<i;if(ga==-1)ga=gm;else if(ga!=gm)ga=0;}b.forcedGamma=ga;for(U s:o.P){int z=pc(a&s);for(int i:b.atoms)assert(pc(A[i].h&s)==z);b.qt.push_back(z);}for(U y:Y){int mi=63,mx=0;for(int i:b.atoms){int c=pc(A[i].h&y);mi=min(mi,c);mx=max(mx,c);}b.cmi.push_back(mi);b.cma.push_back(mx);}}
  if(l){for(auto&b:L[l-1].b){set<int>s;for(int i:b.atoms)s.insert(o.id[i]);b.child.assign(s.begin(),s.end());}for(U v:L[l-1].P){L[l-1].kid.emplace_back();for(int j=0;j<o.P.size();j++)if(v&o.P[j]){assert((v&o.P[j])==o.P[j]);L[l-1].kid.back().push_back(j);}assert(L[l-1].kid.back().size()<=2);}}if(l<6)fm|=1<<order[l];}}
const vector<Act>&options(int l,int bin,int q){auto key=make_tuple(l,bin,q);auto it=cache.find(key);if(it!=cache.end())return it->second;auto&arr=cache[key];auto &ids=L[l].b[bin].child;Act op;op.q.resize(ids.size());auto f=[&](auto&&r,int j,int n)->void{if(j==ids.size()-1){op.q[j]=n;
  if(L[l].b[bin].type==11)for(int a=0;a<ids.size();a++)if(op.q[a]>L[l+1].b[ids[a]].atoms.size())return;
  op.qv.assign(L[l+1].P.size(),0);for(int a=0;a<ids.size();a++)for(int u=0;u<op.qv.size();u++)op.qv[u]+=op.q[a]*L[l+1].b[ids[a]].qt[u];arr.push_back(op);return;}for(int i=0;i<=n;i++){op.q[j]=i;r(r,j+1,n-i);}};f(f,0,q);return arr;}
int singletonDemand(U t){return 10*pc(t)+(singletonSur&&((t&1)!=0));}
array<int,120>fullDescriptor{};
bool isoViable(int l,Nec const&sel){
 // The first mark is the unique exceptional singleton if any. Among equally required labels,
 // sort each native column distribution lexicographically, beginning with the true-cut degree.
 array<array<unsigned char,120>,7> labels{};int byGamma[128]={};
 for(auto [j,n]:sel){auto& b=L[l].b[j];if(b.forcedGamma&&((byGamma[b.forcedGamma]+=n)>(b.type==11?1:2)))return false;
  auto&r=A[b.atoms[0]];for(int i=0;i<l;i++){int l0=order[i];
    if(b.type==11)labels[i][0]+=n*(r.a[l0]==1);
    else labels[i][1+b.type*9+4+r.a[l0]]+=n;
  }}
 for(int i=1+singletonSur;i<l;i++)if(labels[i-1]<labels[i])return false;
 if(l>singletonSur&&l<7){array<int,120> residual=fullDescriptor,upper{};for(int k=0;k<120;k++){
    for(int i=0;i<l;i++)residual[k]-=labels[i][k];upper[k]=(7-l)*labels[l-1][k];
  }if(upper<residual)return false;}
 return true;
}
bool viable(int l,Nec const&sel,vector<int>&cm){auto&o=L[l];cm.assign(o.P.size(),0);int force[63]={},avail[63]={};for(auto[j,n]:sel){auto&b=o.b[j];for(int c=0;c<cm.size();c++)cm[c]+=n*b.qt[c];for(int c=0;c<o.P.size();c++)if(b.un&o.P[c])avail[c]+=n;if(l>=2)for(int c=0;c<o.P.size();c++)if((b.in&o.P[c])==o.P[c])force[c]+=n;}
 for(int i=0;i<cm.size();i++)if(cm[i]<o.de[i]||avail[i]<o.mxD[i])return false;
 if(l>=2){for(int c=0;c<o.P.size();c++){int mv=0;for(U s=o.P[c];s;s&=s-1)mv+=max(force[c],D[__builtin_ctzll(s)]);if(mv>cm[c])return false;}}
 for(int r=0;r<Y.size();r++){int ma=0;for(auto[j,n]:sel)ma+=n*o.b[j].cma[r];if(ma<yd[r])return false;}
 return true;}
void run(int l,Nec const&sel){if(win)return;if(++vis%500000==0){cout<<"progress base "<<baseN<<" vis "<<vis<<" pass ";for(auto x:cnt)cout<<x<<" ";cout<<endl;}if(vis>limit){partial=true;return;}allv[l]++;vector<int>cm;if(!isoViable(l,sel)||!viable(l,sel,cm))return;
 for(int i=0;i<L[l].P.size();i++)if((L[l].P[i]&singleMask)==L[l].P[i]&&cm[i]!=singletonDemand(L[l].P[i]))return;
 cnt[l]++;
 if(l==stopLevel){writes++;if(out.is_open()){out<<g<<' '<<writes-1<<' '<<sel.size();for(auto[j,q]:sel)out<<' '<<j<<' '<<q<<' '<<L[l].b[j].atoms.size();for(auto[j,q]:sel)for(int a:L[l].b[j].atoms)out<<' '<<A[a].id;out<<'\n';}if(l==6){win=true;for(auto[j,q]:sel)for(int k=0;k<q;k++)wit.push_back(A[L[l].b[j].atoms[0]].id);}return;}
 auto&o=L[l];auto&nx=L[l+1];vector<int>axis,lo,hi;for(int i=0;i<o.P.size();i++){auto&vv=o.kid[i];if(vv.size()==1)continue;int a=vv[0],b=vv[1];if(pc(nx.P[b])<pc(nx.P[a]))swap(a,b);axis.push_back(a);
 if((nx.P[a]&singleMask)==nx.P[a]){lo.push_back(singletonDemand(nx.P[a]));hi.push_back(lo.back());}
 else{lo.push_back(nx.de[a]);hi.push_back(cm[i]-nx.de[b]);}}
 int s=sel.size(),n=axis.size();vector<int>rr(s);iota(rr.begin(),rr.end(),0);sort(rr.begin(),rr.end(),[&](int i,int j){return options(l,sel[i].first,sel[i].second).size()<options(l,sel[j].first,sel[j].second).size();});vector<vector<int>>sn(s+1,vector<int>(n)),sx=sn;
 for(int t=s-1;t>=0;t--){sn[t]=sn[t+1];sx[t]=sx[t+1];auto [j,q]=sel[rr[t]];auto&ch=o.b[j].child;for(int r=0;r<n;r++){int mi=63,ma=-1;for(int k:ch){int z=nx.b[k].qt[axis[r]];mi=min(mi,z);ma=max(ma,z);}sn[t][r]+=q*mi;sx[t][r]+=q*ma;}}
 vector<int>v(n);Nec below;auto f=[&](auto&&rec,int t)->void{if(win||partial)return;for(int r=0;r<n;r++)if(v[r]+sn[t][r]>hi[r]||v[r]+sx[t][r]<lo[r])return;
 if(t==s){run(l+1,below);return;}auto [j,q]=sel[rr[t]];auto&ch=o.b[j].child;for(auto &op:options(l,j,q)){checks[l]++;int sz=below.size();for(int z=0;z<ch.size();z++)if(op.q[z])below.emplace_back(ch[z],op.q[z]);for(int r=0;r<n;r++)v[r]+=op.qv[axis[r]];rec(rec,t+1);for(int r=0;r<n;r++)v[r]-=op.qv[axis[r]];below.resize(sz);if(win||partial)return;}};f(f,0);}
int main(int ac,char**av){ifstream f(av[1]);stopLevel=atoi(av[2]);limit=atoll(av[3]);if(ac>4&&string(av[4])!="-")out.open(av[4]);int N;f>>g>>p>>h>>N;order.resize(7);for(int&i:order)f>>i;D.resize(63);for(int&i:D)f>>i;for(int k=0;k<N;k++){Atom t;f>>t.id>>t.w;for(int&i:t.a)f>>i;f>>t.h;A.push_back(t);}assert(N==1967&&p>=7&&p<=11&&h==25&&ac>=6&&order[0]==0);array<int,7>old{};int fam=-1;
 for(auto&t:A){auto aa=t.a;sort(aa.begin(),aa.end());if(aa!=old){fam++;old=aa;}t.fam=fam;}assert(fam==11);
 string ss=av[5];replace(ss.begin(),ss.end(),',',' ');stringstream temp(ss);for(int n;temp>>n;)reservePlan.push_back(n);
 assert(reservePlan.size()==12&&reservePlan[11]==p&&accumulate(reservePlan.begin(),reservePlan.end(),0)==25);
 int ones=0,sp=0;for(int j=0;j<12;j++){auto at=find_if(A.begin(),A.end(),[j](auto&t){return t.fam==j;});for(auto c:at->a)if(j==11)fullDescriptor[0]+=(c==1)*reservePlan[j];else fullDescriptor[1+9*j+4+c]+=reservePlan[j];ones+=reservePlan[j]*count(at->a.begin(),at->a.end(),1);sp+=reservePlan[j]*(at->w!=60);}
 singletonSur=ones-70;assert(sp<=1&&singletonSur>=0&&singletonSur<=(sp?0:1));
 setup();if(ac>=7){string planted=av[6];replace(planted.begin(),planted.end(),',',' ');stringstream ss(planted);vector<int> ids;for(int ti;ss>>ti;)ids.push_back(ti);assert(ids.size()==25);array<int,12>q{};for(int id:ids){assert(id>=0&&id<A.size()&&A[id].id==id);q[A[id].fam]++;}
for(int j=0;j<12;j++)assert(q[j]==reservePlan[j]);
for(int l=0;l<7;l++){map<int,int>u;for(int id:ids)u[L[l].id[id]]++;Nec sel(u.begin(),u.end());vector<int>cm;assert(isoViable(l,sel)&&viable(l,sel,cm));for(int i=0;i<L[l].P.size();i++)if((L[l].P[i]&singleMask)==L[l].P[i])assert(cm[i]==singletonDemand(L[l].P[i]));
 if(l<6){map<int,int>nx;for(int id:ids)nx[L[l+1].id[id]]++;for(auto[j,n]:sel){auto&b=L[l].b[j];vector<unsigned char>dest;for(int z:b.child)dest.push_back(nx[z]);const auto&v=options(l,j,n);assert(any_of(v.begin(),v.end(),[&](auto&c){return c.q==dest;}));}
 for(int i=0;i<L[l].P.size();i++)if(L[l].kid[i].size()==2){int a=L[l].kid[i][0],b=L[l].kid[i][1];if(pc(L[l+1].P[b])<pc(L[l+1].P[a]))swap(a,b);int h=0;for(auto[j,m]:nx)h+=m*L[l+1].b[j].qt[a];if((L[l+1].P[a]&singleMask)==L[l+1].P[a])assert(h==singletonDemand(L[l+1].P[a]));else assert(h>=L[l+1].de[a]&&cm[i]-h>=L[l+1].de[b]);}}
}cout<<"PASS: exact planted 25-plane assignment admitted at all 7 cut-graph-free levels incl. options, split intervals, symmetry, quota, all price tests"<<endl;return 0;}cout<<g<<" split levels";for(auto&o:L)cout<<" ["<<o.b.size()<<","<<o.P.size()<<"]";cout<<" tests "<<Y.size()<<endl;Nec sel;auto start=[&](auto&&r,int j,int rem,int bad)->void{if(win||partial)return;if(j==L[0].b.size()){if(!rem){baseN++;run(0,sel);}return;}auto&b=L[0].b[j];int cb=(A[b.atoms[0]].w!=60);for(int n=0;n<=min(rem,cb?1-bad:rem);n++){if(n)sel.emplace_back(j,n);r(r,j+1,rem-n,bad+n*cb);if(n)sel.pop_back();}};for(int t=0;t<12;t++)if(reservePlan[t]){assert(L[0].b[t].type==t);sel.emplace_back(t,reservePlan[t]);}baseN=1;run(0,sel);cout<<"base "<<baseN<<" visited "<<vis<<"; by depth";for(int i=0;i<=stopLevel;i++)cout<<" ["<<allv[i]<<","<<cnt[i]<<","<<checks[i]<<"]";cout<<" cap-open "<<partial<<" buckets "<<writes<<endl;if(win){cout<<"WITNESS";for(auto j:wit)cout<<' '<<j;cout<<endl;}}
