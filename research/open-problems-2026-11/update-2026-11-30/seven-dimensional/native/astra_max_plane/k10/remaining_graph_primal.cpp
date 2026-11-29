// Purely constructive. No lower bound is claimed for a failed run.
// Load only live 10--11 cut graph representatives; do not impose their symmetries on noncut slots.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U u){return __builtin_popcountll(u);}U R=19287417723ull;int rnd(int m){R^=R<<7;R^=R>>9;return R%m;}
int main(int ac,char**av){
 if(ac<6)return 2;string dir=av[1];int runs=atoi(av[3]),iterations=atoi(av[4]);R^=stoull(av[5]);set<int>dead{173,177,400,532,729,311,307,612,920,914,808};
 ifstream dd(av[2]);string s;getline(dd,s);while(getline(dd,s)){istringstream ss(s);int g;if(ss>>g)dead.insert(g);}
 vector<pair<int,int>>graphs;ifstream gg(dir+"/six10.graphs");while(getline(gg,s)){istringstream ss(s);int g,m,e;ss>>g>>m>>e;if(e>=10&&e<=11&&!dead.count(g))graphs.emplace_back(g,m);}
 if(graphs.empty()){cout<<"no live graphs listed\n";return 0;}
 vector<int>pt;U sing=0;for(int j=1;j<128;j++)if(pc(j)<=3){if(pc(j)==1)sing|=1ull<<pt.size();pt.push_back(j);}
 vector<pair<int,int>>E;int ij[7][7];vector<U>cut;
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){ij[i][j]=ij[j][i]=E.size();E.emplace_back(i,j);U z=0;for(int l=0;l<63;l++)if(pc(pt[l]&((1<<i)|(1<<j)))==1)z|=1ull<<l;cut.push_back(z);}
 vector<U>h;vector<int>ids,ga;array<vector<int>,63>row;ifstream ff(dir+"/nonedge.bin",ios::binary);int id=0;U z;
 auto gamma=[&](U v){int got=0;for(int b=1;b<128;b++)if(pc(b)==4||pc(b)==6){bool ok=true;for(U t=v;t;t&=t-1)if(!(pc(pt[__builtin_ctzll(t)]&b)&1)){ok=false;break;}if(ok){assert(!got);got=b;}}assert(got);return got;};
 while(ff.read((char*)&z,8)){int w=0;for(U t=z;t;t&=t-1){int k=pc(pt[__builtin_ctzll(t)]);w+=k==1?10:k==2?2:1;}if(w==60){for(U t=z;t;t&=t-1)row[__builtin_ctzll(t)].push_back(h.size());h.push_back(z);ids.push_back(id);ga.push_back(gamma(z));}id++;}assert(h.size()==441);
 vector<U>special{0};vector<int>gs{0};ifstream cc(dir+"/classes.txt");int d,w;array<int,7>v;while(cc>>d>>w){for(auto&x:v)cc>>x;if(w!=45&&w!=46&&w!=48)continue;U z=0;for(int j=0;j<63;j++){int a=0;for(int b=0;b<7;b++)if(pt[j]>>b&1)a+=v[b];if(a==d)z|=1ull<<j;}special.push_back(z);gs.push_back(gamma(z));}
 map<pair<int,int>,int>record;int global=100;cout<<"live_graphs "<<graphs.size()<<" mixed_classes "<<special.size()-1<<"\n"<<flush;
 for(int rr=0;rr<runs;rr++){
   auto [g,mask]=graphs[rnd(graphs.size())];int mode=rnd(12);mode=mode<7?0:1+(mode-7)%(special.size()-1);
   array<int,7>perm{0,1,2,3,4,5,6};for(int j=6;j>0;j--)swap(perm[j],perm[rnd(j+1)]);
   int m=0;for(int j=0;j<21;j++)if(mask>>j&1)m|=1<<ij[perm[E[j].first]][perm[E[j].second]];
   int slots=25-pc(m)-(mode!=0),lim=(mode==0);array<int,63>cov{},wt{};array<int,128>gc{};array<int,441>tab{};wt.fill(1);if(mode)gc[gs[mode]]++;
   auto update=[&](U t,int sign){for(;t;t&=t-1)cov[__builtin_ctzll(t)]+=sign;};
   for(int j=0;j<21;j++)if(m>>j&1)update(cut[j],1);update(special[mode],1);
   vector<int>col(slots);for(auto&q:col){int best=-999,k=0;for(int j=0;j<80;j++){int t=rnd(441);if(gc[ga[t]]>=2)continue;int sc=0;for(U a=h[t];a;a&=a-1){int i=__builtin_ctzll(a);sc+=max(0,10-cov[i])-(cov[i]>=10&&(sing>>i&1)?10:0);}if(sc>best||sc==best&&!rnd(++k+1)){q=t;best=sc;}}while(gc[ga[q]]>=2)q=rnd(441);gc[ga[q]]++;update(h[q],1);}
   int best=100,idle=0;auto bc=col;auto cv=cov;auto bg=gc;
   for(int it=0;it<iterations;it++){
    U def=0,eq=0,hi=0,wm[5]{};int loss=0,ex=0;for(int i=0;i<63;i++){U z=1ull<<i;if(cov[i]<10)def|=z,loss+=10-cov[i];else if(cov[i]==10)eq|=z;else hi|=z;if(z&sing)ex+=max(0,cov[i]-10);for(int b=0;b<5;b++)if(wt[i]>>b&1)wm[b]|=z;}
    if(loss==0){cout<<"WITNESS graph "<<g<<" cutmask "<<m<<" mode "<<mode<<" fixed_nonunit_mask "<<special[mode]<<" noncuts";for(int x:col)cout<<' '<<ids[x];cout<<"\n63counts";for(int x:cov){assert(x>=10);cout<<' '<<x;}cout<<endl;return 0;}
    int ob=loss+max(0,ex-lim);if(ob<best){best=ob;bc=col;bg=gc;cv=cov;idle=0;if(best<=2){auto ky=make_pair(g,mode);if(!record.count(ky)||record[ky]>best){record[ky]=best;cout<<"NEAR "<<ob<<" raw "<<loss<<" singleton_excess "<<ex<<" graph "<<g<<" mode "<<mode<<" cutmask "<<m<<" columns";for(int x:col)cout<<' '<<ids[x];cout<<endl;}}if(ob<global){global=ob;cout<<"global "<<ob<<" graph "<<g<<" mode "<<mode<<" run "<<rr<<" it "<<it<<endl;}}else ++idle;
    if(idle>120+rnd(140)){col=bc;gc=bg;cov=cv;wt.fill(1);for(int j=0;j<slots;j++)if(!rnd(6)){int o=col[j];gc[ga[o]]--;update(h[o],-1);int q;do q=rnd(441);while(gc[ga[q]]>=2);col[j]=q;gc[ga[q]]++;update(h[q],1);}idle=0;continue;}
    if(it%10==9){for(U x=def;x;x&=x-1){int i=__builtin_ctzll(x);wt[i]=min(30,wt[i]+1);}if(!rnd(40))for(auto&x:wt)x=max(1,x/2);}
    U t=def;int a=rnd(pc(t));while(a--)t&=t-1;int r=__builtin_ctzll(t);
    auto ww=[&](U x){return pc(x&wm[0])+2*pc(x&wm[1])+4*pc(x&wm[2])+8*pc(x&wm[3])+16*pc(x&wm[4]);};
    int bj=-1,bq=-1,bs=-100000,ties=0;bool full=!rnd(4);int L=full?slots:4+rnd(5);
    for(int jj=0;jj<L;jj++){int j=full?jj:rnd(slots);int o=col[j];U old=h[o],need=def|(eq&old);int base=ww((def|eq)&old);
     for(int q:row[r]){if(q==o||ga[q]!=ga[o]&&gc[ga[q]]>=2)continue;U hq=h[q];int dx=pc((hq&~old)&sing&(eq|hi))-pc((old&~hq)&sing&hi);int val=ww(hq&need)-base-4*(max(0,ex+dx-lim)-max(0,ex-lim));if(tab[q]>it&&val<=0)continue;if(val>bs){bj=j;bq=q;bs=val;ties=1;}else if(val==bs&&!rnd(++ties)){bj=j;bq=q;}}
    }
    if(bj<0||!rnd(90)){bj=rnd(slots);bq=-1;for(int z=0;z<90;z++){int q=row[r][rnd(row[r].size())];if(q!=col[bj]&&(ga[q]==ga[col[bj]]||gc[ga[q]]<2)){bq=q;break;}}if(bq<0){idle=999;continue;}}
    int o=col[bj];gc[ga[o]]--;gc[ga[bq]]++;update(h[o],-1);update(h[bq],1);col[bj]=bq;tab[o]=it+3+rnd(8);
   }if(rr%300==299)cout<<"runs "<<rr+1<<" global "<<global<<endl;
 }cout<<"Heuristic exhausted, never a lower bound.\n";
}
