"""Unrestricted-original-P true 11-slot assignment. Transfer TWO rank-surviving puncture theorems onto every honest potential height/contribution support. Envelopes used only as upper bounds. Checks aggregate rows + columns on all 2^11 label subsets unless union lower trivial; one triangular-only row is impossible by full triangle puncture, a possible pentagonal singleton is retained."""
from pathlib import Path
import subprocess,sys,os,time
from nine_six_pure_physical import h,D,L

def build():
 src=(D/'phys.cpp').read_text();w=''' int facCount[32]{};for(int j=0;j<n;j++)for(UM t=BJ[j];t;t&=t-1)facCount[__builtin_ctz(t)]++;UM CR[11]{};for(int j=0;j<n;j++){M possible=chosen[j]>=0?bit(chosen[j]):0;if(chosen[j]<0){for(M a=unused&~used;a;a&=a-1){int i=__builtin_ctzll(a);if(allowed[i]&bit(j))possible|=bit(i);}}for(int k=0;k<11;k++)if(possible&cWith[k])CR[k]|=1u<<j;}
 for(int side=0;side<2;side++){int I[11],ns=0;UM V[11];for(int k=0;k<11;k++){UM M=side?CR[k]:~zz[k];int pc=__builtin_popcount(M);if(pc==0||(pc==1&&(side||facCount[__builtin_ctz(M)]==3))){gfail++;return false;}if(pc<=11)I[ns]=k,V[ns++]=M;}
 auto gHall=[&](auto&&f,int at,int nt,UM mask)->bool{for(int i=at;i<ns;i++){UM u=mask|V[i];int p=__builtin_popcount(u);if(nt+1>=2&&p<=nt+1)return false;if(p<=(nt+ns-i)&&!f(f,i+1,nt+1,u))return false;}return true;};if(!gHall(gHall,0,0,0)){gfail++;return false;}}
''';a=src.index(' array<vector<int>,11>priv;');src=src[:a]+w+src[a:];p=D/'physR.cpp';p.write_text(src);subprocess.run(['g++','-std=c++17','-O3','-I',h,p,'-o',D/'physR'],check=True)
def run(k,step,cap):
 s=(h/'nine_six_pure_physical.py').read_text();s=s.replace("str(D/'phys')","str(D/'physR')").replace("dest=L/f'sixP_{k}.log'","dest=L/f'sixR_{k}.log'");a=s.index(";env={'D0':D");s=s[:a]+s[a:].replace(";env={'D0':D",''' ;s=s.replace('B=[];env=dict(',''' + repr("done|={int(l.split()[0].split('_')[1])for f in L.glob('sixP_?.log')for l in f.open()if l.rstrip().endswith('NONE')};B=[];env=dict(") + ''');env={'D0':D''',1);nu={'__name__':'r','__file__':str(h/'nine_six_pure_physical.py')};exec(s,nu);nu['run'](k,step,cap)
if __name__=='__main__':
 if len(sys.argv)==1:build()
 else:run(*map(int,sys.argv[1:]))
