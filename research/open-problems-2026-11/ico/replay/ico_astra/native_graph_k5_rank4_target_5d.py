from pathlib import Path
from collections import Counter
import subprocess,sys
p=Path(__file__).resolve().parent;t=p/'nativeGraph';s,h,sh,mo,cap=map(int,sys.argv[1:]);S=t/'K5rank4ang.dat';C=[];already=set()
for a in list(t.glob(f'K5rank4FiveLow_{s}_*.dat'))+list(t.glob(f'K5rank4A5_{s}_*.dat')):
 for l in a.open():
  u=l.split()
  if u and int(u[1])==0:already.add(int(u[0]))
for l in S.open():
 b=l.split();i=int(b[0]);q=list(map(int,b[6:]))
 if i in already or sum(x.bit_count()<3 for x in q)!=h or i%mo!=sh:continue
 C.append(l)
c=t/f'K5rank4Active_{s}_{h}_{sh}_{mo}_{cap}.tmp';c.write_text(''.join(C));out=t/f'K5rank4A5_{s}_{h}_{sh}_{mo}_{cap}.dat';print('targeted source rank2 charts after prior sound results',s,h,len(C),flush=True);subprocess.run(['/tmp/ico9sixpure/r4r59lok',t/'K5rank4geom.dat',c,out,str(s),'0','1',str(cap),t/'K5rank4Signs.dat'],check=True)
