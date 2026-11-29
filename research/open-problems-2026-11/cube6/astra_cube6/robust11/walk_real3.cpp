// Construction heuristic only: two-column resampling keeps exactly all seven singleton totals.
// No numerical or absence conclusion is used as infeasibility evidence.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using V=array<int,7>;using Plan=array<int,27>;
uint64_t st=100987812983ull;U rng(){st^=st<<7;st^=st>>9;return st;}int rn(int n){return rng()%n;}int pc(U v){return __builtin_popcountll(v);}
int debt(int j){const char* q=getenv("SECOND_MISSING");return (j==0)+(q&&atoi(q)==j);}
int singles(int j){const char*a=getenv("POSITIVE");return debt(j)-(a&&atoi(a)==j);}
struct Pair{int a,b;U un,in;};vector<Pair> g[2200];vector<V>vs;vector<U>H;vector<int>Z,P3;vector<int>by[128];const int ALLN=56;
int main(int ac,char**av){if(ac>1)st+=strtoull(av[1],0,0);int runs=ac>2?atoi(av[2]):30000,len=ac>3?atoi(av[3]):7000;
 int pt[56],z=0;for(int v=1;v<128;v++)if(pc(v)==2||pc(v)==3)pt[z++]=v;assert(z==56);V aa{};auto gen=[&](auto&&self,int i,int n)->void{if(i<7){for(int k=0;k<=n;k++)aa[i]=k,self(self,i+1,n-k);return;}if(n)return;U mask=0;int sup=0,t=0,h=1;for(int k=0;k<7;k++){if(aa[k])sup|=1<<k,t+=h;h*=3;}for(int i=0;i<56;i++){int s=0;for(int k=0;k<7;k++)if(pt[i]>>k&1)s+=1-aa[k];if(s==1)mask|=1ull<<i;}by[sup].push_back(vs.size());vs.push_back(aa);H.push_back(mask);Z.push_back(sup);P3.push_back(t);};gen(gen,0,5);assert(H.size()==462);
 vector<unsigned>edgeBit(462);vector<int>em0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)em0.push_back((1<<i)|(1<<j));
 for(int a=0;a<462;a++)if(*max_element(vs[a].begin(),vs[a].end())==1){int m=(~Z[a])&127;edgeBit[a]=1u<<(find(em0.begin(),em0.end(),m)-em0.begin());}
 vector<int>eDeg(7);for(int j=0;j<21;j++)for(int i=0;i<7;i++)if(em0[j]>>i&1)eDeg[i]|=1<<j;
 vector<unsigned char>allow(1<<21,0);int sn=0;for(int i=0;i<7;i++)sn+=debt(i);static const int FULL7=(1<<21)-1;for(int mask=0;mask<=FULL7;mask++){int k=pc(mask);if(k>17||k<9)continue;bool ok=true;for(int i=0;i<7;i++)if(7*pc(mask&eDeg[i])<6*k-83-5*debt(i)-(2-debt(i)))ok=false;if(!ok)continue;
 if(k==18){int d1=0,d2=0,d3=0;for(int i=0;i<7;i++){int z=pc((~mask)&eDeg[i]);d1+=z==1;d2+=z==2;d3+=z==3;}if(d3|| (d2==2&&d1==2))continue;}allow[mask]=1;}
 auto pmask=[&](const Plan&A){unsigned all=0;for(int c:A){unsigned e=edgeBit[c];if(all&e)return UINT_MAX;all|=e;}return all;};
 for(int a=0;a<462;a++)for(int b=a;b<462;b++)g[P3[a]+P3[b]].push_back({a,b,H[a]|H[b],H[a]&H[b]});
 vector<pair<int,Plan>>pool;if(const char*file=getenv("WARM")){ifstream f(file);int cost;Plan q;while(f>>cost){for(int&k:q)f>>k;if(pmask(q)!=UINT_MAX&&allow[pmask(q)])pool.push_back({cost,q});}cerr<<"loaded allowed native seeds "<<pool.size()<<endl;}
 int global=100;long long moves=0;int hist[60]{};
 for(int r=0;r<runs;r++){Plan A{};if(pool.size()&&rn(4)){A=pool[rn(pool.size())].second;}
 else{int np=9+rn(7),ne[21],capr[27]{},slots[27]{},deg[7]{};iota(ne,ne+21,0);for(int i=20;i;i--)swap(ne[i],ne[rn(i+1)]);for(int j=0;j<np;j++){int e=em0[ne[j]];A[j]=by[127^e][0];for(int i=0;i<7;i++)deg[i]+=(e>>i)&1;}int sum=0;for(int i=0;i<7;i++)sum+=singles(i);int q3=np-4-sum;for(int j=np;j<27;j++)capr[j]=j<np+q3?3:4;bool good=true;for(int i=0;i<7;i++){int idx[27];iota(idx,idx+27,0);for(int j=26;j>np;j--)swap(idx[j],idx[np+rn(j-np+1)]);stable_sort(idx+np,idx+27,[&](int a,int b){return capr[a]>capr[b];});int r=16+singles(i)-np+deg[i];if(r<0||r>27-np){good=false;break;}for(int k=np;k<np+r;k++){int j=idx[k];if(!capr[j])good=false;capr[j]--;slots[j]|=1<<i;}}if(!good){r--;continue;}for(int j=np;j<27;j++){assert(!capr[j]&&!by[slots[j]].empty());A[j]=by[slots[j]][rn(by[slots[j]].size())];}}
 unsigned check=pmask(A);if(check==UINT_MAX||!allow[check]){r--;continue;}
 auto change=[&](int i,int j,int a,int b){if(rn(2))swap(a,b);A[i]=a;A[j]=b;};
 auto move=[&](){int i=rn(27),j=rn(26);j+=j>=i;auto&v=g[P3[A[i]]+P3[A[j]]];unsigned curr=pmask(A)&~(edgeBit[A[i]]|edgeBit[A[j]]);for(int trial=0;trial<15;trial++){auto x=v[rn(v.size())];unsigned aa=edgeBit[x.a],eb=edgeBit[x.b];if((aa&eb)||((aa|eb)&curr)||!allow[curr|aa|eb])continue;change(i,j,x.a,x.b);break;}};
 for(int k=0;k<10+r%24;k++)move();int c[56]{},w[56];fill(w,w+56,1);auto update=[&](int a,int n){for(U x=H[a];x;x&=x-1)c[__builtin_ctzll(x)]+=n;};for(int a:A)update(a,1);int best=999,idle=0;Plan BA=A;
 for(int it=0;it<len;it++,moves++){U le9=0,le10=0,e10=0,e11=0,e12=0,W[4]{};int loss=0;for(int t=0;t<56;t++){U k=1ull<<t;if(c[t]<=9)le9|=k;if(c[t]<=10){le10|=k;loss+=11-c[t];}if(c[t]==10)e10|=k;if(c[t]==11)e11|=k;if(c[t]==12)e12|=k;for(int h=0;h<4;h++)if(w[t]>>h&1)W[h]|=k;}
 if(loss<best){best=loss;BA=A;idle=0;}else idle++;if(loss<global){global=loss;cout<<"new minimum "<<loss<<" r "<<r<<" move "<<moves<<" seeds";for(int a:A){cout<<" ";for(int k:vs[a])cout<<k;}cout<<endl;}if(loss==2-sn){assert(allow[pmask(A)]);cout<<"TRUE native target loss2; rest "<<loss<<" native seed";for(int a:A){cout<<" ";for(int k:vs[a])cout<<k;}cout<<endl;array<int,7>d{};for(int a:A)for(int j=0;j<7;j++)d[j]+=!vs[a][j];for(int i=0;i<7;i++)assert(d[i]==11-singles(i));return 0;}
 if(it%13==5){for(U x=le10;x;x&=x-1){int t=__builtin_ctzll(x);w[t]=min(15,w[t]+1);}if(!rn(13))for(int&t:w)t=max(1,t/2);}
 if(idle>170+rn(60)){A=BA;for(int k=0;k<2+rn(5);k++)move();fill(c,c+56,0);fill(w,w+56,1);for(int a:A)update(a,1);idle=0;continue;}
 auto val=[&](U m){return pc(m&W[0])+2*pc(m&W[1])+4*pc(m&W[2])+8*pc(m&W[3]);};int bb=-10000,ties=0,ii=-1,jj=-1,aa1=-1,aa2=-1;
 unsigned fullcuts=pmask(A);assert(fullcuts!=UINT_MAX&&allow[fullcuts]);int N=7+rn(8);if(rn(30)==0)N=65;for(int u=0;u<N;u++){int i=rn(27),j=rn(26);j+=j>=i;int a=A[i],b=A[j];U un=H[a]|H[b],in=H[a]&H[b],D1=le10|(e11&un)|(e12&in),D2=le9|(e10&un)|(e11&in);int prev=val(D1&un)+val(D2&in);unsigned curr=fullcuts&~(edgeBit[a]|edgeBit[b]);for(auto&x:g[P3[a]+P3[b]]){unsigned aa=edgeBit[x.a],eb=edgeBit[x.b];if((aa&eb)||((aa|eb)&curr)||!allow[curr|aa|eb])continue;if((x.a==a&&x.b==b)||(x.a==b&&x.b==a))continue;int sc=val(D1&x.un)+val(D2&x.in)-prev;if(sc>bb)bb=sc,ties=0;if(sc==bb&&rn(++ties)==0)ii=i,jj=j,aa1=x.a,aa2=x.b;}}
 if(ii<0)continue;update(A[ii],-1);update(A[jj],-1);change(ii,jj,aa1,aa2);update(aa1,1);update(aa2,1);
 }hist[min(59,best)]++;if(pool.size()<35||best<=pool.back().first){pool.push_back({best,BA});stable_sort(pool.begin(),pool.end(),[](auto&a,auto&b){return a.first<b.first;});if(pool.size()>35)pool.erase(pool.begin()+24+rn(12));}if(r%50==49)cout<<"runs "<<r+1<<" moves "<<moves<<" best "<<global<<endl;
 }cout<<"heuristic exhausted; NOT a lower bound"<<endl;return 0;}
