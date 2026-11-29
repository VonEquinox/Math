#include <bits/stdc++.h>
using namespace std;using B=__uint128_t;int P=9,Q=9;vector<int>R(9),C(9),e(9);int bc(int x){return __builtin_popcount(x);}
struct UF{int p[200],v[200]={};UF(){iota(p,p+200,0);}pair<int,int>root(int x){int s=0;while(p[x]!=x){s^=v[x];x=p[x];}return{x,s};}void fix(int x,int b){p[x]=81;v[x]=b;}};
#include "witness_coupled43.hpp"
int main(){mt19937 rng(74169);int trueFixed=0,noFixed=0,loose=0,rejects=0;
 for(int id=0;id<6500;id++){int x[9][9];int h=5+rng()%5;int perm[9];iota(perm,perm+9,0);shuffle(perm,perm+9,rng);
 for(int i=0;i<9;i++)for(int j=0;j<9;j++)x[i][j]=i==j?1:(id%2==0?((perm[j]-perm[i]+9)%9<=4?0:-1):((rng()%2)?(int)(rng()%2):-1));
 if(id%2){bool bad=false;for(int i=0;i<9;i++){int r=0,c=0;for(int j=0;j<9;j++)r+=x[i][j]>=0,c+=x[j][i]>=0;if(r>7||c>7)bad=true;}if(bad){id--;continue;}}
 for(int j=0;j<9;j++){C[j]=0;e[j]=0;for(int i=0;i<9;i++)if(x[i][j]>=0){e[j]++;if(i<h)C[j]|=1<<i;}}
 for(int i=0;i<h;i++){R[i]=0;for(int j=0;j<9;j++)if(x[i][j]>=0)R[i]|=1<<j;}
 bool actual=true;
 for(bool tr:{false,true})for(int i=0;i<(tr?9:h);i++){
  if(tr&&bc(C[i])!=e[i])continue;
  auto val=[&](int r,int c){return tr?x[c][r]:x[r][c];};
  bool good=false;for(int j=0;j<9;j++)if(val(i,j)==1){bool witness=true;
   for(int k=0;k<(tr?9:h);k++)if(k!=i){
    bool unsafe=false,other=false;for(int l=0;l<9;l++)if(val(k,l)==1){unsafe|=val(i,l)==0;other|=(l!=j&&val(i,l)==1);}
    bool free_source=(val(k,j)<0)&&!unsafe;
    bool dedicated=(val(k,j)==1)&&!unsafe&&!other;
    if(free_source||dedicated){witness=false;break;}
   }if(witness){good=true;break;}
  }if(!good){actual=false;break;}
 }
 for(bool pin:{false,true}){UF f;for(int i=0;i<h;i++)for(int j=0;j<9;j++)if(x[i][j]>=0&&(pin||rng()%2))f.fix(i*9+j,x[i][j]);bool got=wc43::run(h,f,nullptr);
   if(actual&&!got){cerr<<"FALSE NEGATIVE "<<id<<" h="<<h<<" pin="<<pin<<"\n";return 1;}
   if(pin){if(actual)trueFixed++;else noFixed++;if(!got)rejects++;}else if(actual)loose++;
 }}
 cout<<"PASS 6500 sparse signed fixed/completion trials; compatible point-pinned "<<trueFixed<<", partially free certified witness assignments "<<loose<<", vacuous negatives "<<noFixed<<", actually rejected pinned "<<rejects<<"; budgets return undecided as safe.\n";
}
