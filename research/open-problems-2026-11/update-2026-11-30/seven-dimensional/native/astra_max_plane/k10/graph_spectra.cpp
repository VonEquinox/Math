// Exact graph-conditioned layer, flat and signed-character capacities for the residual K=10 cover.
// Input raw list of graph-permitted columns and type frequencies (can be supersets). No float or random search.
#include <bits/stdc++.h>
using namespace std;using M=uint64_t;int pop(M x){return __builtin_popcountll(x);}
using PF=vector<pair<M,int>>;struct Feat{PF weighted;array<int,63> y{};array<int,4>lo,hi;};
M layer[4]={};int pts[63],lay[63];vector<Feat>F;set<array<int,63>>old;
void add(PF b){
 Feat a;a.weighted=b;a.lo.fill(INT_MAX);a.hi={};for(int j=0;j<63;j++){int s=0;for(auto [m,w]:b)if(m>>j&1)s+=w;a.y[j]=s;a.lo[lay[j]]=min(a.lo[lay[j]],s);a.hi[lay[j]]=max(a.hi[lay[j]],s);}
 if(old.insert(a.y).second)F.push_back(a);}
int dimw(int d,int k){int W[7][7]={{},{60},{30,30},{20,10,20},{15,5,5,15},{12,3,2,3,12},{10,2,1,1,2,10}};return W[d][k-1];}
void initF(){
 int j=0;for(int s=1;s<128;s++)if(pop(s)<=3){pts[j]=s;lay[j]=pop(s);layer[lay[j]]|=1ull<<j;j++;}
 for(int j=0;j<63;j++)add({{1ull<<j,1}});
 for(int h=1;h<128;h++)if(!(pop(h)%2)){M om=0;for(int j=0;j<63;j++)if(pop(h&pts[j])%2)om|=1ull<<j;
  for(int e=1;e<8;e++){M q=0;for(int z=1;z<=3;z++)if(e>>(z-1)&1)q|=om&layer[z];add({{q,1}});}
 }
 array<int,7> a{};auto part=[&](auto&&self,int i,int n)->void{if(i<7){for(int v=0;v<=n;v++){a[i]=v;self(self,i+1,max(n,v+1));}return;}if(n<2||n>=7)return;
 M laws[4]={};for(int j=0;j<63;j++){int s=pts[j],v=0,u=0;for(int k=0;k<7;k++){if(s>>k&1)v|=1<<a[k];else u|=1<<a[k];}if(v&u)continue;int l=min(pop(v),pop(u));laws[l]|=1ull<<j;}
 PF p,l;for(int i=1;i<=n/2;i++){p.push_back({laws[i],dimw(n-1,i)});l.push_back({laws[i],1});add({{laws[i],1}});}add(p);add(l);
 };part(part,1,1);
}
int main(int ac,char**av){if(ac<5)return 2;initF();string dir=av[1];int mode=atoi(av[4]);vector<M>col;M v;ifstream bin(dir+"/nonedge.bin",ios::binary);while(bin.read((char*)&v,8))col.push_back(v);assert(col.size()==223538);
 ifstream tf(av[2]);int T,ng;tf>>T;vector<array<int,3>>typ(T);map<array<int,3>,int>tid;for(int j=0;j<T;j++){for(int&k:typ[j])tf>>k;tid[typ[j]]=j;}
 vector<int>cs(col.size(),-1);vector<vector<unsigned char>>w(col.size());int F0=F.size();
 for(int ix=0;ix<(int)col.size();ix++){M x=col[ix];array<int,3>t;for(int l=1;l<=3;l++)t[l-1]=pop(x&layer[l]);auto it=tid.find(t);if(it==tid.end())continue;int tt=it->second;cs[ix]=tt;int cost=60-10*t[0]-2*t[1]-t[2];if((mode==0&&cost)||(mode>=1&&cost>(mode==3?30:18)))continue;
  auto&f=w[ix];f.reserve(F0);for(auto&A:F){int v=0;for(auto [m,y]:A.weighted)v+=y*pop(x&m);assert(v<=255);f.push_back(v);}}
 tf>>ng;using Entry=pair<int,vector<pair<int,int>>>;vector<vector<Entry>> opt(22);for(int v=0;v<ng;v++){
  int en,op,K;tf>>en>>op>>K;vector<pair<int,int>>z;int non=0,co=0;for(int i=0;i<K;i++){int t,x;tf>>t>>x;z.emplace_back(t,x);int c=60-10*typ[t][0]-2*typ[t][1]-typ[t][2];if(c)non+=x,co+=c*x;}
  if(mode==0&&non||mode==1&&(non!=1||co>18)||mode==2&&(non>1||co>18))continue;opt[en].push_back({op,z});
 }
 ifstream gf(dir+"/six10.graphs"),cf(dir+"/coarse.in");int id,g,E,m,n;struct Gr{int E;array<int,63>d;};vector<Gr>gg;
 while(gf>>id>>g>>E>>m>>n){Gr x;x.E=E;for(int&t:x.d)gf>>t;gg.push_back(x);}
 ofstream out(av[3]);long long nraw=0,npass=0;int ngpass=0;while(cf>>id>>n){auto gr=gg[id];vector<vector<int>>C(T);for(int i=0;i<n;i++){int j;cf>>j;if(!w[j].empty())C[cs[j]].push_back(j);}
 vector<array<short,2>> MM;MM.resize(T*F0,{256,-1});for(int t=0;t<T;t++)for(int j:C[t])for(int f=0;f<F0;f++){auto&y=MM[t*F0+f];y[0]=min(y[0],short(w[j][f]));y[1]=max(y[1],short(w[j][f]));}
 vector<int>dy(F0);array<int,4>D{};for(int i=0;i<63;i++)D[lay[i]]+=gr.d[i];for(int f=0;f<F0;f++)dy[f]=inner_product(gr.d.begin(),gr.d.end(),F[f].y.begin(),0);
 int gp=0;for(auto&[o,types]:opt[gr.E]){nraw++;bool ok=true;array<int,4>ex{};for(int l=1;l<=3;l++)ex[l]=-D[l];for(auto [t,c]:types){if(C[t].empty()){ok=false;break;}for(int l=1;l<=3;l++)ex[l]+=c*typ[t][l-1];}if(!ok||min({ex[1],ex[2],ex[3]})<0)continue;
 for(int f=0;f<F0;f++){int l=0,r=0,lo=dy[f],hi=dy[f];for(int i=1;i<=3;i++)lo+=ex[i]*F[f].lo[i],hi+=ex[i]*F[f].hi[i];for(auto [t,c]:types){auto& a=MM[t*F0+f];l+=c*a[0];r+=c*a[1];}if(r<lo||hi<l){ok=false;break;}}
 if(ok){out<<id<<" "<<o<<"\n";npass++;gp++;}}
 ngpass+=bool(gp);
 }cout<<"mode="<<mode<<" features="<<F0<<" all_graph_type_pairs="<<nraw<<" interval_survivors="<<npass<<" graphs="<<ngpass<<endl;}
