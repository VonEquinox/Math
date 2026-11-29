// Nonlinear integer multiplicities in a quotient parity space. A term with
// compulsory multiplicity m contributes an exact m-fold XOR sumset; selected
// other terms are enlarged to their linear span. A failed capped calculation
// is always skipped, not rejected.
#define main hidden_family_synd
#include "syndrome_filter.cpp"
#undef main
using V=vector<U>;struct Z{int count;V S;Basis basis;};
struct Count{long long q=0,n=0,m=0;};Count nf;
V join(const V&a,const V&b,int limit){if(1ll*a.size()*b.size()>4ll*limit)return {};V z;z.reserve(a.size()*b.size());for(U x:a)for(U y:b)z.push_back(x^y);sort(z.begin(),z.end());z.erase(unique(z.begin(),z.end()),z.end());return (z.size()<=(size_t)limit)?z:V();}
int parity(const vector<Z>&terms,U goal,int keep,int lim){nf.q++;Basis b;
 for(int j=0;j<(int)terms.size();j++)if(!(keep>>j&1))for(U v:terms[j].basis.b)if(v)b.put(v);
 goal=b.rem(goal);if(!goal)return 1; // retaining the base choices is always attainable in this projected test
 vector<V> lists;for(int j=0;j<(int)terms.size();j++)if(keep>>j&1){
  V z;for(U x:terms[j].S)z.push_back(b.rem(x));sort(z.begin(),z.end());z.erase(unique(z.begin(),z.end()),z.end());if(z.size()==1)continue;
  for(int i=0;i<terms[j].count;i++)lists.push_back(z);
 }
 if(lists.empty())return -1;
 sort(lists.begin(),lists.end(),[](auto&a,auto&b){return a.size()<b.size();});V a={0},v={0};
 for(auto &z:lists){auto &q=a.size()<v.size()?a:v;auto w=join(q,z,lim);if(w.empty()){nf.m++;return 0;}q.swap(w);}
 nf.n++;if(a.size()>v.size())a.swap(v);for(U u:a)if(binary_search(v.begin(),v.end(),u^goal))return 1;return -1;
}
bool check(const C&c,const vector<int>&d,int lim){int E[4]={};U goal=0;for(int i=0;i<63;i++)if(d[i]&1)goal|=1ull<<i;
 vector<Z>seed;auto term=[&](int n,V a){if(!n)return;if(n&1)goal^=a[0];U base=a.front();Z z{n};set<U>un;for(U x:a){U y=x^base;z.basis.put(y);un.insert(y);}z.S.assign(un.begin(),un.end());seed.push_back(move(z));};
 for(int i=0;i<(int)c.n.size();i++){V v;for(int j:c.cols[i])v.push_back(A[j]);for(int l=1;l<=3;l++)E[l]+=c.n[i]*pc(v[0]&layer[l]);term(c.n[i],v);}
 for(int l=1;l<=3;l++){V v;for(U m=layer[l];m;m&=m-1){E[l]-=d[__builtin_ctzll(m)];v.push_back(m&-m);}if(E[l]<0)return false;term(E[l],v);}
 int ng=c.n.size(),all=(1<<seed.size())-1,exc=all^((1<<ng)-1);vector<int>which;
 for(int e=exc;;e=(e-1)&exc){
   which.push_back(e);for(int j=0;j<ng;j++){which.push_back(e|1<<j);for(int k=0;k<j;k++)if(c.n[k]<=2&&c.n[j]<=2)which.push_back(e|1<<j|1<<k);}
   if(!e)break;}
 for(int z:which)if(z&&parity(seed,goal,z,lim)<0)return false;return true;
}
int main(int ac,char**av){string pre=av[1];ifstream g(pre+".graphs");int i,h,e,o,n;vector<vector<int>>ds;while(g>>i>>h>>e>>o>>n){ds.emplace_back(63);for(int&v:ds.back())g>>v;}
 {ifstream f("nonedge.bin",ios::binary);U a;while(f.read((char*)&a,8))A.push_back(a);}int r=0;for(int x=1;x<128;x++)if(pc(x)<=3)layer[pc(x)]|=1ull<<r++;
 ifstream f(av[2]);ofstream out(av[3]);string line;int yes=0,ct=0;while(getline(f,line)){istringstream s(line);C c;s>>c.g>>c.o>>n;c.cols.resize(n);for(int j=0;j<n;j++){int t,h,m;s>>t>>h>>m;c.t.push_back(t);c.n.push_back(h);c.cols[j].resize(m);}for(auto &v:c.cols)for(int&h:v)s>>h;
 if(check(c,ds[c.g],stoi(av[4]))){yes++;out<<line<<endl;}ct++;if(ct%25==0)cout<<ct<<" surviving "<<yes<<" sumset probed "<<nf.q<<" exact-enumerated "<<nf.n<<" capped "<<nf.m<<endl;}
 cout<<"TOTAL "<<ct<<" surviving "<<yes<<" sumset probed "<<nf.q<<" exact-enumerated "<<nf.n<<" capped "<<nf.m<<endl;return 0;}
