"""Second 65-chart physical completion with reverse native face/point order and independent face bound. Avoid the first-pass early private owner propagation even when testing terminal outcomes."""
from pathlib import Path
import subprocess,json,sys
p=Path(__file__).resolve().parent;t=p/'nativeGraph';a=(p/'folded_nine_face_mapping.cpp').read_text();a=a.replace('own[25][20]','own[32][32]').replace('q+20','q+32')
a=a.replace('unsigned P=D->T[t],S=f.s;M H=D->H[t];return native','''unsigned P=D->T[t],S=f.s;M H=D->H[t];if(ub(S)==3&&sz(S)!=sz(P))return false;
 for(int h=0;h<D->m;h++)if(ass[h]>=0){unsigned U=P&D->T[h],W=S&F[ass[h]].s;if(!U!=!W||sz(U)>sz(W))return false;if(U&&ub(W)==prank(U)&&sz(U)!=sz(W))return false;}
 return native''')
a=a.replace('if(u>>t&1)','if(u>>t&1)').replace('for(int t=0;t<D->m;t++)if(!(used>>t&1))','for(int t=D->m-1;t>=0;t--)if(!(used>>t&1))').replace('for(int f:xx){','reverse(xx.begin(),xx.end());for(int f:xx){');a=a.replace('#include<bits/stdc++.h>','#include<algorithm>\n#include<vector>\n#include<array>\n#include<fstream>\n#include<iostream>\n#include<sstream>\n#include<map>\n#include<set>\n#include<cassert>\n#include<cstdint>\n#include<string>')
(p/'native_graph_k5_rank4_cold_face.cpp').write_text(a);subprocess.run(['g++','-O2','--param','ggc-min-expand=4','--param','ggc-min-heapsize=2048','-std=c++17',p/'native_graph_k5_rank4_cold_face.cpp','-o','/tmp/ico9sixpure/r4r59cold'],check=True)
for side in(0,1):
 Z=[]
 for l in(t/'K5rank4ang.dat').open():
  row=list(l.split());h=sum(int(i).bit_count()<3 for i in row[6:]);n=int(row[5])
  if h>=3 and n>=(22 if side else 20):Z.append(l)
 c=t/f'K5rank4ColdActualCharts{side}.dat';c.write_text(''.join(Z));A=t/f'K5rank4ActualCold{side}.dat';subprocess.run(['/tmp/ico9sixpure/r4r59cold',t/'K5rank4geom.dat',c,A,str(side),'0','1','15000'],check=True);st=[list(map(int,l.split()))for l in A.open()];print('COLD actually inspected physical branch',side,len(st),'closed',sum(r[1]==0 for r in st),'unresolved',[(q[0],q[1])for q in st if q[1]],flush=True)
