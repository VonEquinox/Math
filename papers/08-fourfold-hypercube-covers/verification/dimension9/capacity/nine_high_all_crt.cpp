// Exhaustive integer lifts of triples of residue multisets. The default
// denominator range is the multiples of four. The all-even mode also
// includes denominators congruent to two modulo four above two.
#include<bits/stdc++.h>
#include <cassert>
using namespace std;using A=array<int,10>;using LL=long long;const int X=1369,NB=(X+63)/64;using Bits=array<uint64_t,NB>;int q,u,m,B,d,P[3],invD[30],wt[6]={0,4953,982,371,157,100},t[10],ordr[10],a[10],count1[32],count2[32],c1[X],c2[X],masks[3][X],scoremax=0,pc[512],sm[512],pr[512],lo[512];vector<int>avail[32];string dir;int TH=29637;long long tri,nontrivial,nodes,leaves,highs;set<A>sol;struct Res{A ar{};array<int,32>freq{};Bits possible{};};map<int,vector<Res>>catalog;
void fillB(Res&r,int p){r.possible.fill(0);for(int i=-B;i<=B;i++)if(i&&i!=d){int g=(i%p+p)%p*invD[p]%p;if(r.freq[g])r.possible[(i+B)>>6]|=1ULL<<((i+B)&63);}}
int score(A v){int z=0;for(int x=1;x<512;x++){sm[x]=sm[pr[x]]+v[lo[x]];if(sm[x]==d)z+=wt[min(pc[x],10-pc[x])];}return z;}
void dfs(int lv,int sum,int begin){nodes++;if(lv==m){if(sum!=(2-q)*d)return;int g=d;for(int j=0;j<m;j++)g=gcd(g,abs(a[j]));if(g!=1)return;leaves++;A aa{};fill(aa.begin(),aa.begin()+q,d);copy(a,a+m,aa.begin()+q+u);sort(aa.begin(),aa.end());int z=score(aa);scoremax=max(z,scoremax);if(z>=TH){highs++;if(sol.insert(aa).second){cout<<d<<' '<<z;for(int v:aa)cout<<' '<<v;cout<<'\n';}}return;}
int r=t[ordr[lv]];auto &ls=avail[r];for(int j=begin;j<(int)ls.size();j++){int v=ls[j],b=v+B,u=c1[b],w=c2[b];if(!count1[u]||!count2[w])continue;a[lv]=v;count1[u]--;count2[w]--;dfs(lv+1,sum+v,lv+1<m&&t[ordr[lv+1]]==r?j:0);count1[u]++;count2[w]++;}}
int main(int ac,char**av){
    if (ac < 4 || ac > 6 || (ac == 6 && string(av[5]) != "all-even")) {
        cerr << "usage: lift RESIDUE_DIR UNITS ZEROS [THRESHOLD [all-even]]\n";
        return 2;
    }
    const int denominator_step = ac == 6 ? 2 : 4;
    dir=av[1];q=atoi(av[2]);u=atoi(av[3]);if(ac>4)TH=atoi(av[4]);m=10-q-u;int DB[10]={1,1,1,2,3,6,14,32,76,195};B=(m-1)*max(1,q-1)*DB[m-2];int D=DB[m-1];for(int x=1;x<512;x++){pr[x]=x&(x-1);lo[x]=__builtin_ctz((unsigned)x);pc[x]=1+pc[pr[x]];}
    for (int p : {13, 17, 19, 23}) {
        ifstream f(dir+"/n9_allmod_"+to_string(q)+"_"+to_string(u)+"_"+to_string(p)+".txt");
        if (!f) {
            cerr << "Missing residue catalog for modulus " << p << '\n';
            return 2;
        }
        int score_bound;
        while (f >> score_bound) {
            Res r;
            for (int i = 0; i < m; ++i) {
                if (!(f >> r.ar[i]) || r.ar[i] < 0 || r.ar[i] >= p) {
                    cerr << "Invalid residue catalog for modulus " << p << '\n';
                    return 2;
                }
                ++r.freq[r.ar[i]];
            }
            if (score_bound >= TH) catalog[p].push_back(r);
        }
    }
for(d=4;d<=D;d+=denominator_step){int ix=0;for(int p:{23,19,17,13})if(d%p&&ix<3){P[ix++]=p;int v=1;while(v*d%p!=1)v++;invD[p]=v;for(auto&r:catalog[p])fillB(r,p);}assert(ix==3);
for(int b=0;b<2*B+1;b++){int a=b-B;c1[b]=(a%P[1]+P[1])%P[1]*invD[P[1]]%P[1];c2[b]=(a%P[2]+P[2])%P[2]*invD[P[2]]%P[2];masks[0][b]=(a%P[0]+P[0])%P[0]*invD[P[0]]%P[0];}
for(auto &rr:catalog[P[0]])for(auto &ss:catalog[P[1]]){Bits both;for(int j=0;j<NB;j++)both[j]=rr.possible[j]&ss.possible[j];for(auto&uu:catalog[P[2]]){tri++;for(int j=0;j<P[0];j++)avail[j].clear();unsigned su=0,sw=0,so=0;for(int v=0;v<NB;v++){uint64_t b=both[v]&uu.possible[v];while(b){int j=v*64+__builtin_ctzll(b);b&=b-1;int c=masks[0][j];avail[c].push_back(j-B);so|=1U<<c;su|=1U<<c1[j];sw|=1U<<c2[j];}}
bool ok=1;for(int j=0;j<m;j++){if(!(so>>rr.ar[j]&1)||!(su>>ss.ar[j]&1)||!(sw>>uu.ar[j]&1)){ok=0;break;}ordr[j]=j;t[j]=rr.ar[j];}if(!ok)continue;
sort(ordr,ordr+m,[&](int i,int j){return make_pair(avail[t[i]].size(),t[i])<make_pair(avail[t[j]].size(),t[j]);});copy(ss.freq.begin(),ss.freq.end(),count1);copy(uu.freq.begin(),uu.freq.end(),count2);nontrivial++;dfs(0,0,0);}}
cerr<<"q="<<q<<" d="<<d<<" residue triples "<<tri<<" able "<<nontrivial<<" lifted "<<leaves<<" hits "<<highs<<" maximum "<<scoremax<<endl;}
cerr<<"DONE q "<<q<<" d bound "<<D<<" B "<<B<<" triples "<<tri<<" systems "<<nontrivial<<" DFS "<<nodes<<" distinct >=threshold "<<sol.size()<<" maximum among lifted "<<scoremax<<endl;}
