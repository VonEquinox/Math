// Constructive stochastic search with a complete fixed layer/cut-graph census;
// never use a failure of this program as a lower bound.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U m){return __builtin_popcountll(m);}struct C{int g,o;vector<vector<int>>J;vector<int>mult;};
int main(int ac,char**av){
 int K=atoi(av[1]),step=atoi(av[2]),rounds=atoi(av[3]);mt19937 rng(atoi(av[4]));string pp=av[5];vector<array<int,63>>D;{ifstream f(pp+".graphs");int i,g,e,o,n;while(f>>i>>g>>e>>o>>n){D.emplace_back();for(int&d:D.back())f>>d;}}
 vector<U>A;{ifstream f("nonedge.bin",ios::binary);U x;while(f.read((char*)&x,8))A.push_back(x);}
 map<pair<int,int>,vector<int>>se;{ifstream f(av[7]);int g,o,h;while(f>>g>>o>>h){auto&v=se[{g,o}];v.resize(h);for(int&q:v)f>>q;}}
 vector<C>cases;{ifstream f(av[6]);int g,o,n;while(f>>g>>o>>n){C c{g,o};vector<int>sz;for(int i=0;i<n;i++){int t,z,m;f>>t>>z>>m;c.mult.push_back(z);sz.push_back(m);}for(int k:sz){c.J.emplace_back(k);for(int&j:c.J.back())f>>j;}cases.push_back(move(c));}}
 vector<int> order,low(cases.size(),100);for(int i=0;i<(int)cases.size();i++)order.push_back(i);
 for(int rep=0;rep<rounds;rep++){shuffle(order.begin(),order.end(),rng);for(int ci:order){auto&c=cases[ci];auto&groups=c.J;auto&seed=se[{c.g,c.o}];auto&d=D[c.g];vector<int>cid,t,inv;array<int,63>cv{},pen{};
  for(int p=0;p<(int)groups.size();p++){auto&v=groups[p];vector<int>w;for(int j:seed)if(find(v.begin(),v.end(),j)!=v.end()&&w.size()<c.mult[p]&&rep%3!=2)w.push_back(j);
   while(w.size()<c.mult[p])w.push_back(v[rng()%v.size()]);for(int j:w){cid.push_back(j);t.push_back(p);if(v.size()>1)inv.push_back(cid.size()-1);for(U s=A[j];s;s&=s-1)cv[__builtin_ctzll(s)]++;}}
  int h=cid.size(),rec=900,last=-100;vector<int>tab(h);for(int it=0;it<step;it++){
   int missed=0;for(int i=0;i<63;i++)missed+=max(0,d[i]-cv[i]);if(missed<rec)rec=missed,last=it;
   if(missed<low[ci]){low[ci]=missed;if(missed==1){cout<<"graph "<<c.g<<" deficit "<<missed<<" rep "<<rep<<" iteration "<<it<<" planes";for(int j:cid)cout<<" "<<j;cout<<endl;}if(missed==0){cout<<"WITNESS "<<c.g<<" "<<c.o<<" noncut";for(int j:cid)cout<<" "<<j;cout<<endl;return 0;}}
   if(inv.empty())break;
   if(it-last>=20 && it%6==0)for(int i=0;i<63;i++)if(cv[i]<d[i])pen[i]=min(15,pen[i]+1);
   U p1=0,p2=0,p3=0;for(int i=0;i<63;i++){if(pen[i]>=2)p1|=1ull<<i;if(pen[i]>=4)p2|=1ull<<i;if(pen[i]>=8)p3|=1ull<<i;}
   int bo=-1,newj=-1,bs=-9999;unsigned ties=0;
   int scan=min(4,(int)inv.size());for(int ii=0;ii<scan;ii++){int o=inv[(rng()%inv.size())];for(int j=0;j<2&&tab[o]>it;j++)o=inv[rng()%inv.size()];
    U old=A[cid[o]],s1=0,s2=0;for(int k=0;k<63;k++){int cc=cv[k]-((old>>k)&1);if(cc<d[k])s1|=1ull<<k;else if(cc==d[k])s2|=1ull<<k;}
    auto score=[&](U a){return 40*pc(a&s1)+5*pc(a&s1&p1)+7*pc(a&s1&p2)+13*pc(a&s1&p3)+pc(a&s2);};int b0=score(old);auto&v=groups[t[o]];
    int n=(int)v.size(),m=n<1000?n:512;for(int f=0;f<m;f++){int j=v[n==m?f:rng()%n];if(j==cid[o])continue;int s=score(A[j])-b0;if(s>bs||(s==bs&&rng()%++ties==0)){if(s>bs)ties=1;bs=s;bo=o;newj=j;}}
   }
   if(bo<0)continue;if((it-last>30&&rng()%13==0)||rng()%145==0){bo=inv[rng()%inv.size()];auto&v=groups[t[bo]];newj=v[rng()%v.size()];}
   U b=A[cid[bo]]^A[newj],u=A[cid[bo]]&b,w=A[newj]&b;for(;u;u&=u-1)cv[__builtin_ctzll(u)]--;for(;w;w&=w-1)cv[__builtin_ctzll(w)]++;
   cid[bo]=newj;tab[bo]=it+2;
  }
 }
 map<int,int>f;for(int a:low)f[a]++;cout<<"pass "<<rep<<" best deficits";for(auto [v,c]:f)cout<<" "<<v<<":"<<c;cout<<endl;
 }return 0;
}
