// Constructive only: deficits/failure have NO mathematical lower bound meaning.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U x){return __builtin_popcountll(x);}
struct Root{int id,h,m;array<int,63>d;vector<int>c;};
int main(int ac,char**av){int K=atoi(av[1]),M=atoi(av[2]),seed=atoi(av[3]),reps=atoi(av[4]),steps=atoi(av[5]);mt19937 rng(seed);
 string S="six"+to_string(K);vector<Root>r;{ifstream f(S+".graphs");int i,m,e,o,n;while(f>>i>>m>>e>>o>>n){Root q{i,M-e,m};for(int&d:q.d)f>>d;r.push_back(q);}}
 vector<U>a;{ifstream f("nonedge.bin",ios::binary);U x;while(f.read((char*)&x,8))a.push_back(x);}{ifstream f(av[6]);int i,n;while(f>>i>>n){r[i].c.resize(n);for(int&j:r[i].c)f>>j;}}
 vector<int> order;for(auto&g:r)if(g.c.size())order.push_back(g.id);shuffle(order.begin(),order.end(),rng);map<int,int>best;for(int i:order)best[i]=10000;
 for(int rep=0;rep<reps;rep++){
  auto rr=order;shuffle(rr.begin(),rr.end(),rng);
  for(auto gi:rr){auto&g=r[gi];int n=g.c.size(),h=g.h;vector<int>x(h),tab(h);array<int,63>cov{},pen{};for(int&v:x){v=rng()%n;for(U p=a[g.c[v]];p;p&=p-1)cov[__builtin_ctzll(p)]++;}
   int rrbest=9999,lastImproved=-80;for(int it=0;it<steps;it++){
    int def=0;for(int j=0;j<63;j++)def+=max(0,g.d[j]-cov[j]);
    if(def<rrbest){rrbest=def;lastImproved=it;}
    if(def<best[gi]){best[gi]=def;if(def<=1){cout<<"graph "<<gi<<" deficit "<<def<<" rep "<<rep<<" iteration "<<it<<" planes";for(int j:x)cout<<" "<<g.c[j];cout<<endl;}}
    if(def==0){
     cout<<"EXACT WITNESS "<<K<<" "<<M<<" graph "<<gi<<" mask "<<g.m<<" noncut IDs";for(int j:x)cout<<" "<<g.c[j];cout<<endl;return 0;
    }
    if(it-lastImproved>25&&it%9==0)for(int j=0;j<63;j++)if(cov[j]<g.d[j])pen[j]=min(7,pen[j]+1);
    U pl=0;for(int j=0;j<63;j++)if(pen[j]>=2)pl|=1ull<<j;
    int bo=-1,bi=-1,bscore=-10000;unsigned ties=0;
    // Scan every possible replacement for small roots, stratified samples for larger ones.
    int maxOut=(it%15==0?min(h,3):1+(rng()%min(3,h)));
    for(int io=0;io<maxOut;io++){int o=rng()%h;for(int t=0;t<4&&tab[o]>it;t++)o=rng()%h;U old=a[g.c[x[o]]],d1=0,d2=0;
     for(int j=0;j<63;j++){int c=cov[j]-int((old>>j)&1);if(c<g.d[j])d1|=1ull<<j;else if(c==g.d[j])d2|=1ull<<j;}
     int base=32*pc(old&d1)+4*pc(old&d1&pl)+pc(old&d2);int B= (n<1800?n:1024);
     for(int u=0;u<B;u++){int ix=B==n?u:rng()%n;if(ix==x[o])continue;U cur=a[g.c[ix]];
      int score=32*pc(cur&d1)+4*pc(cur&d1&pl)+pc(cur&d2)-base;
      if(score>bscore||(score==bscore&&rng()%++ties==0)){if(score>bscore)ties=1;bscore=score;bo=o;bi=ix;}
     }
    }
    if(bo<0)continue;
    if((it-lastImproved>30&&rng()%11==0)||rng()%130==0){bo=rng()%h;bi=rng()%n;}
    for(U temp=a[g.c[x[bo]]];temp;temp&=temp-1)cov[__builtin_ctzll(temp)]--;
    x[bo]=bi;tab[bo]=it+2;for(U temp=a[g.c[x[bo]]];temp;temp&=temp-1)cov[__builtin_ctzll(temp)]++;
   }
  }
  map<int,int> freq;for(auto&[i,v]:best)freq[v]++;cout<<"pass "<<rep<<" best distribution:";for(auto[f,n]:freq)cout<<" "<<f<<":"<<n;cout<<endl;
 }
 return 0;
}
