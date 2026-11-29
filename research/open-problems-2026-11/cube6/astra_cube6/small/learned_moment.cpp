// Each nonnegative triple-threshold mask is a genuine integer weight in {0,1,2,3}.
// Any algorithm may suggest it; membership in exact per-group sumsets is what prunes.
#define main hidden_moments
#include "sig_moments.cpp"
#undef main
int main(int ac,char**av){string pre=av[1],file=av[2],out=av[3];int lim=ac>4?atoi(av[4]):4;
 ifstream f(pre+".graphs");int g,z,e,o,n;vector<vector<int>>ds;while(f>>g>>z>>e>>o>>n){ds.emplace_back(63);for(int&v:ds.back())f>>v;}
 {ifstream h("nonedge.bin",ios::binary);U a;while(h.read((char*)&a,8))AS.push_back(a);}make();F.clear();ehit.clear();tab.resize(AS.size());
 ifstream in(file),wei(file+".weights");ofstream ot(out);int no=0,yes=0;long long a=0,b=0;
 while(in>>g>>o>>n){Cas c;c.g=g;c.o=o;c.cols.resize(n);for(int j=0;j<n;j++){int t,h,m;in>>t>>h>>m;c.t.push_back(t);c.n.push_back(h);c.cols[j].resize(m);}for(auto&J:c.cols)for(int&k:J)in>>k,a++;
  int gg,oo,nw;assert(wei>>gg>>oo>>nw);assert(g==gg&&o==oo);F.clear();ehit.clear();for(int t=0;t<nw;t++){array<U,3> v;for(U&x:v)wei>>x;assert(!(v[1]&~v[0])&&!(v[2]&~v[1]));add(v,{1,1,1});}
  for(auto&V:c.cols)for(int j:V){auto&t=tab[j];t.clear();for(auto&f:F)t.push_back(val(f,AS[j]));}
  vector<int>sp;bool ok=true;for(int rr=0;rr<lim;rr++){int was=0;for(auto&v:c.cols)was+=v.size();if(!prune(c,ds[g],sp,true)){ok=false;break;}int remains=0;for(auto&v:c.cols)remains+=v.size();if(was==remains)break;}
  if(ok){yes++;ot<<g<<" "<<o<<" "<<n;for(int j=0;j<n;j++)ot<<" "<<c.t[j]<<" "<<c.n[j]<<" "<<c.cols[j].size();for(auto&v:c.cols)for(int j:v)ot<<" "<<j,b++;ot<<endl;}no++;
 }
 cout<<"TOTAL "<<no<<" profiles "<<yes<<" directed-moment feasible; columns "<<a<<" to "<<b<<endl;return 0;}
