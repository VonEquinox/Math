"""Fourth degrees depend only on B active triple and positive A, not on the negative coordinate in the triple. Start from the frozen homogeneous case; h unrestricted incidence sheets are subtracted on 62 intact points only."""
from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'pair_pure_upper.cpp').read_text()
def sub(a,b):
 global s
 assert a in s,a;s=s.replace(a,b)
sub('assert(ac==6);int lowid','assert(ac==7);int nh=atoi(av[6]);assert(nh>=1&&nh<=5);int Bact[10],jj=0;for(int i=2;i<7;i++)for(int j=i+1;j<7;j++)Bact[jj++]=124^(1<<i)^(1<<j);int lowid')
sub('census.size()==53','census.size()==(vector<int>{53,32,18,9,4,2})[nh]')
sub('vector<int>c;W w{};', '''// 11 visits to every intact point, plus nh transported hits at q so a WHOLE native 2111 column may be subtracted.
 for(int q:Q) normal[q]+=nh*pointW[3][q];normal[0]-=24*nh;
 vector<int>c;W w{};''')
sub('T=27;','T=27-nh;')
sub('int V[28],n=0;','int V[28],n=0,fs[10]{},nf=0;')
sub('assert(v>0&&v<64&&v!=3&&n<27);V[n++]=v;','if(v>=64){assert(v<=73);fs[v-64]++;nf++;}else{assert(v>0&&v!=3&&n<27);V[n++]=v;}')
sub('y=normal;int c6','assert(nf==nh);y=normal;int c6')
sub('for(auto&e:it->second)if(ab>>e.a&1)check32(e.cs,e.a,(total-35*e.a)/20);','''auto ori=[&](auto&&self,int d)->void{if(d==10){for(auto&e:it->second)if(ab>>e.a&1)check32(e.cs,e.a,(total-35*e.a)/20);return;}int r=Bact[d]|1,t=Bact[d]|2;for(int i=0;i<=fs[d];i++){y[r]+=24*i;y[t]+=24*(fs[d]-i);self(self,d+1);y[r]-=24*i;y[t]-=24*(fs[d]-i);}};ori(ori,0);''')
(p/'crossless_shadow_upper.cpp').write_text(s)
