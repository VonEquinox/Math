"""Generate eight-direction code from tracked seven-direction algorithms while replacing its expensive scan by precomputed exact (2,3)-circuit multiplicities."""
from pathlib import Path
import re
s=Path('seven_direction_multiplicity.cpp').read_text()
s=re.sub(r'\b(7|14|35|128)\b',lambda m:{'7':'8','14':'16','35':'56','128':'256'}[m[1]],s).replace('{0,1,2,3,4,5,6}','{0,1,2,3,4,5,6,7}')
# ci,orig-index,base-index,zeros,sign word: original header has five items in each as required.
s=s.replace('void check(){nall++;int nshort=z;for(auto&c:sm){int t=1;for(int j:c)t*=m[j];nshort+=t;}if(nshort<need)return;ns++;','void check(int nshort){ns++;')
s=s.replace('void gen(int g,int l){if(!g){if(!l)check();return;}','''struct Decor{int z;array<unsigned char,16>m;int s;};vector<Decor>ds;vector<unsigned char>L[224],basecost;int ix3[8][8][8];
void gen(int g,int l){if(!g){if(!l){Decor d;d.z=z;d.s=z;for(int i=0;i<16;i++)d.m[i]=m[i];for(int i=0;i<8;i++)d.s+=m[2*i]*m[2*i+1];ds.push_back(d);}return;}''')
s=s.replace('ifstream in(av[1]);','''for(z=0;z<=1;z++)gen(8,11-z);assert(ds.size()==116736);for(auto&d:ds)basecost.push_back(d.s);
for(int u=0;u<56;u++){auto[i,j,k]=tri[u];ix3[i][j][k]=u;for(int f=0;f<4;f++)for(auto&d:ds){auto&m=d.m;int b=f&1,c=f>>1;L[4*u+f].push_back(m[2*i]*m[2*j+b]*m[2*k+c]+m[2*i+1]*m[2*j+(1-b)]*m[2*k+(1-c)]);}}
ifstream in(av[1]);''')
s=s.replace('auto a=np;for(z=0;z<=1;z++)gen(8,11-z);','''auto a=np;auto cnt=basecost;for(int h=8;h<(int)sm.size();h+=2){auto&c=sm[h];assert(c.size()==3);int x=c[0],y=c[1],w=c[2],u=ix3[x/2][y/2][w/2],b=(x^y)&1,d=(x^w)&1;auto&v=L[4*u+b+2*d];for(int j=0;j<(int)ds.size();j++)cnt[j]+=v[j];}
nall+=ds.size();for(int j=0;j<(int)ds.size();j++)if(cnt[j]>=need){auto&d=ds[j];z=d.z;copy(d.m.begin(),d.m.end(),m);check(cnt[j]);}''')
s=s.replace('7-direction quotiont','8-direction quotient')
Path('eight_direction_multiplicity.cpp').write_text(s)
s=Path('seven_direction_reduce.cpp').read_text()
s=re.sub(r'\b(7|14|35)\b',lambda m:{'7':'8','14':'16','35':'56'}[m[1]],s).replace('{0,1,2,3,4,5,6}','{0,1,2,3,4,5,6,7}').replace('bad>best[8]','bad>best[9]')
Path('eight_direction_reduce.cpp').write_text(s)
