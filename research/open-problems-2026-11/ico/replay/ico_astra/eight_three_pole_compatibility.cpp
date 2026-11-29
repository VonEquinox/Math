// Continue on the three independent size-two pairs. The SAME three true physical poles must witness all three independently necessary pair tests; witnesses from different coordinate frames cannot be glued by fiat. Add an integer short/long Hall test on all 27 true tangent signatures and the sharp native matching for complete 8-point contexts.
#define main old_hall_main
#include "eight_mirror_capacity.cpp"
#undef main
using W=uint32_t;struct Po{int dg;W cap[2];int mate[30];};int main(int ac,char**av){assert(ac==7);ifstream fin(av[1]),pairsets(av[2]),oi(av[3]),prof(av[4]);ofstream out(av[5]),proof(av[6]);int np,ngeo;fin>>np>>ngeo;vector<Po>P(np);for(auto&p:P){int key,ide;fin>>key>>p.dg>>ide>>p.cap[0]>>p.cap[1];for(int&i:p.mate)fin>>i;}
 vector<vector<int>>ix(np,vector<int>(np));for(auto&m:ix)for(auto&i:m)oi>>i;vector<int>roots;set<int>ss;for(int i=0;i<np;i++)if(ss.insert(ix[i][i]).second)roots.push_back(i);
 vector<vector<unsigned char>>OK;int id,n;while(pairsets>>id>>n){assert(id==OK.size());vector<unsigned char>o(ngeo);for(int j=0,i;j<n;j++){pairsets>>i;o[i]=1;}OK.push_back(o);}
 int K=27;int bits[27],uu[27];U adj[27]={};for(int i=0;i<K;i++){bits[i]=(i%3>0)+2*(i/3%3>0)+4*(i/9>0);for(int j=0;j<K;j++){bool good=1;for(int p:{1,3,9})if(i/p%3&&i/p%3!=j/p%3)good=false;if(good)adj[i]|=U(1)<<j;}}
 struct T{array<int,27>counts{};int cubes;};map<array<int,3>,T>cache;
 auto geo=[&](int a,int b,int c)->T&{array<int,3>key{a,b,c};auto[it0,add]=cache.try_emplace(key);auto&t=it0->second;if(!add)return t;
 for(int j=0;j<30;j++){int s=0,w=1;for(int r:key){s+=w*((P[r].cap[0]>>j&1)?1:(P[r].cap[1]>>j&1)?2:0);w*=3;}t.counts[s]++;}
 set<int>cube;for(int x=0;x<30;x++){int v[8]={x};bool ok=1;int mask=1<<x;for(int so=1;so<8&&ok;so++){v[so]=-1;for(int d=0;d<3;d++)if(so>>d&1){int q=P[key[d]].mate[v[so^(1<<d)]];if(q<0||(v[so]>=0&&v[so]!=q)){ok=0;break;}v[so]=q;}if(ok){if(mask>>v[so]&1)ok=0;else mask|=1<<v[so];}}if(ok)cube.insert(mask);}t.cubes=cube.size();return t;};
 int tot=0,old=0,none=0;long long cand=0,hall=0,chec=0,cubes=0;while(prof>>id){int rid[3],sw[3];for(int j=0;j<3;j++)prof>>rid[j]>>sw[j];int V[16],N=0,ns=0;for(int j=0;j<16;j++){prof>>V[j];int a=V[j]*(1<<__builtin_popcount(j%8));N+=a;if(j<8)ns+=a;}int l3=max({0,V[7]+V[15]-(N-30),V[7]-(ns-10)});int C[2][27];for(int j=0;j<K;j++)C[0][j]=V[bits[j]],C[1][j]=V[bits[j]+8];int compatible=0,good=0,sa=-1,sb=-1,sc=-1;vector<array<int,4>>cert;
 auto pair=[&](int ja,int a,int b){return OK[rid[ja]][sw[ja]?ix[b][a]:ix[a][b]];};
 for(int a:roots){if(good)break;for(int b=0;b<np&&!good;b++){if(!pair(0,a,b))continue;for(int c=0;c<np&&!good;c++){if(!pair(1,a,c)||!pair(2,b,c))continue;compatible++;cand++;auto &t=geo(a,b,c);if(t.cubes<l3){cert.push_back({a,b,c,-1});cubes++;continue;}
 int src=81,sk=82,ss=83,ls=84;Din h(85);h.add(src,ss,30);h.add(src,ls,20);for(int j=0;j<K;j++){if(t.counts[j])h.add(54+j,sk,t.counts[j]);for(int z=0;z<2;z++)if(C[z][j]){h.add(z?ls:ss,z*K+j,C[z][j]);for(U u=adj[j];u;u&=u-1)if(t.counts[__builtin_ctzll(u)])h.add(z*K+j,54+__builtin_ctzll(u),30);}}
 if(h.flow(src,sk)==30){good=1;sa=a;sb=b;sc=c;break;}int cut=0;for(int j=0;j<K;j++)if(t.counts[j]&&h.lv[54+j]<0)cut|=1<<j;int demand=0,x=0,y=0;for(int j=0;j<K;j++){if(cut>>j&1)demand+=t.counts[j];if(adj[j]&cut)x+=C[0][j],y+=C[1][j];}assert(demand>x+min(20,y));cert.push_back({a,b,c,cut});hall++;}
 }}
 if(!compatible)old++;if(!good){none++;proof<<id<<" "<<cert.size();for(auto&z:cert)for(int v:z)proof<<" "<<v;proof<<"\n";}out<<id<<" "<<(!good)<<" "<<(!compatible)<<" "<<sa<<" "<<sb<<" "<<sc<<"\n";tot++;if(tot%400==0)cout<<"true three-pole profiler "<<tot<<" contradictions "<<none<<" pure pair incompatibility of frames "<<old<<" distinct geometry instantiated "<<cache.size()<<endl;
 }
 cout<<"PASS trivariate native external poles: physical H3 orbits for first of 257 poles "<<roots.size()<<"; source profiles "<<tot<<" full impossible "<<none<<" of which no common pair witness "<<old<<"; partial triples tested before first possible assignment "<<cand<<"; literal integer Hall cuts "<<hall<<" and native complete-cube count contradictions "<<cubes<<"; all others OPEN."<<endl;}
