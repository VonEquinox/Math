from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'pair_boundary_general_prep.cpp').read_text()
native=r'''
int qhit[462],jump[462];vector<pair<int,int>> opt[7];
void nativeguard(){for(int j=0;j<462;j++){auto b=cols[j];auto hit=[&](int s){int v=0;for(int k=0;k<7;k++)if(s>>k&1)v+=1-b[k];return int(v==1);};qhit[j]=hit(3);for(int i=2;i<7;i++)jump[j]+=hit(3|(1<<i))-hit(1<<i);}
 for(int j=0;j<7;j++){set<pair<int,int>>t;for(int i:c221[j])t.insert({qhit[i],jump[i]});opt[j].assign(t.begin(),t.end());}}
bool guard(){int hits=0,delta=0;for(int id:H)hits+=qhit[id],delta+=jump[id];auto rec=[&](auto&&self,int i,int h0,int d)->bool{if(h0+2>h||d+3*(h-h0)<0)return false;if(i==(int)Z.size())return true;for(auto [t,g]:opt[Z[i]])if(self(self,i+1,h0+t,d+g))return true;return false;};return rec(rec,0,hits,delta);}
'''
s=s.replace('void save(){',''+native+'\nvoid save(){if(!guard())return;')
s=s.replace('void go(int i,int first,int left){','void go(int i,int first,int left){if(!guard())return;')
s=s.replace('init();for(int i=0;', 'init();nativeguard();for(int i=0;')
(p/'pair_guard_second_high.cpp').write_text(s)
t=(p.parent.parent/'lower_relax_independent.cpp').read_text()
t=t.replace(' bool gfpass(',r''' bool exact(const V&d){P res=goal;for(int j=0;j<105;j++)if(selected[j])for(int i=0;i<21;i++)res[i]-=Y[j].h[i]*selected[j];vector<int>ix;for(int l=0;l<35;l++)if(d[l])ix.push_back(l);
 auto f=[&](auto&&self,int at,int j,int count)->bool{if(at==(int)ix.size()){for(int x:res)if(x<0||x%4)return false;return true;}int s=ix[at];if(count<0)count=d[s]/3;if(!count)return self(self,at+1,0,-1);for(int k=j;k<4;k++){for(int i=0;i<21;i++)res[i]-=Z[s][k][i];bool ok=self(self,at,k,count-1);for(int i=0;i<21;i++)res[i]+=Z[s][k][i];if(ok)return true;}return false;};return f(f,0,0,-1);}
 bool gfpass(''')
t=t.replace('if(gfpass(d))++could','if(gfpass(d)&&exact(d))++could')
(p/'generic_second_low.cpp').write_text(t)
s=(p/'pair_boundary_unrestricted_low_extend.cpp').read_text();s=s.replace('using u32=uint32_t;', '''namespace I {
#define main local_independent_main
#include "generic_second_low.cpp"
#undef main
}
using u32=uint32_t;''',1)
s=s.replace('whole++;L::Search q;', '''whole++;I::Branch independent;independent.goal=D;vector<int> native_vars(105);iota(native_vars.begin(),native_vars.end(),0);independent.search(native_vars,Z);lower+=independent.nodes;if(!independent.could)return;
L::Search q;''')
s=s.replace('init();L::init();','init();L::init();I::init();assert(I::Y.size()==105);');s=s.replace('if(!q.sol)return;','if(!q.sol){cerr<<"DISAGREEMENT exact native completion"<<endl;abort();}')
(p/'pair_guard_second_low_v2.cpp').write_text(s)
