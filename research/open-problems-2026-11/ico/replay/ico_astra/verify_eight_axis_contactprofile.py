"""Independent signed census: determine which side of the physical hyperplane a projected vertex lies on ONLY by membership of its support/its one-axis-slot augmentation in the original signed positive-circuit dictionary. Projected positivity determined by no strict containing semicircle, not cyclic determinant products."""
from pathlib import Path
import os,sys,tempfile,subprocess
h=Path(__file__).resolve().parent;s=(h/'eight_axis_contactprofile.cpp').read_text().replace('vector<int>cc;for(int i=0;i<N;i++){int x;f>>x;','bool truec[2048]{};vector<int>cc;for(int i=0;i<N;i++){int x;f>>x;truec[x]=1;')
a=s.index('int cap=0,dt');b=s.index('assert(cap==z[0]+z[1]+z[2]);',a)
s=s[:a]+'''int cap=0,dt[11][11]{},z[3]{};auto hit=[&](int m){int sign=2;if(truec[m])sign=0;else for(int i=0;i<11;i++)if(g[i]==ax){int c=(truec[m|(1<<i)]?-1:1)*sg[i];if(sign!=2)assert(sign==c);sign=c;}assert(sign>=-1&&sign<=1);z[1+sign]++;cap++;};
for(int i=0;i<11;i++)if(g[i]<0||g[i]==ax)z[1+(g[i]<0?0:sg[i])]++,cap++;
for(int i=0;i<11;i++)for(int j=0;j<11;j++)if(g[i]>=0&&g[j]>=0)dt[i][j]=q[ax][g[i]][g[j]]*sg[i]*sg[j];
for(int i=0;i<11;i++)for(int j=i+1;j<11;j++)if(g[i]>=0&&g[j]>=0&&g[i]!=ax&&g[j]!=ax&&!dt[i][j]){bool same=true,opp=true;for(int k=0;k<11;k++){same&=dt[i][k]==dt[j][k];opp&=dt[i][k]==-dt[j][k];}assert(same!=opp);if(opp)hit((1<<i)|(1<<j));}
for(int i=0;i<11;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++){if(!dt[i][j]||!dt[i][k]||!dt[j][k])continue;if((dt[i][j]>0&&dt[i][k]>0)||(dt[j][i]>0&&dt[j][k]>0)||(dt[k][i]>0&&dt[k][j]>0))continue;hit((1<<i)|(1<<j)|(1<<k));}
'''+s[b:]
with tempfile.TemporaryDirectory(prefix='source17sign')as dir:
 t=Path(dir);p=t/'a.cpp';p.write_text(s);e=t/'v';subprocess.run(['g++','-O3','-std=c++17',p,'-o',e],check=True);f=t/'res';subprocess.run([e,h/'eight_sign_three.dat',h/'eight_raw_30.dat',h/'eight_provenance_30.dat',f],check=True);assert f.read_bytes()==(h/'eight_axis_contactprofile.dat').read_bytes()
print('PASS exact source-shore native contact budget independently via original circuit and augmented circuit presence plus complementary strict half-plane native cone; all 529347 signed rows, 151197 dictionaries byte-for-byte.',flush=True)
