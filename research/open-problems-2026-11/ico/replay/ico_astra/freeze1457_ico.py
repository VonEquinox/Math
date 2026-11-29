from pathlib import Path
from collections import Counter
import subprocess,sys
p=Path(__file__).resolve().parent;M=subprocess.check_output([sys.executable,p/'nine37_live_compact.py'],text=True).strip();src=p/'ten_rich10';R={int(a[0]):(int(a[1]),int(a[2]))for l in(src/'allSource.dat').open()if(a:=l.split())};done=set()
for f in src.glob('native_ph_*.log'):
 for l in f.open():
  x=l.split()
  if x and x[-1]=='NONE':
   k,i,m=map(int,x[0][3:].split('_'))
   if R[i][0]==11 and m==2047:done.add(i)
co=Counter(R[i][1]for i in done);a={n:sum(v==n for h,v in R.values())for n in(38,39)};s=[M,'one rich, ten triples: high level N39: '+str((co[39],a[39]))+' closed, N38: '+str((co[38],a[38]))+' complete-and-total, still active',subprocess.check_output([sys.executable,p/'verify_rich39_repeat.py'],text=True).strip()];print('\n'.join(s));(p/'nine_true_top/freeze1457.log').write_text('\n'.join(s)+'\n')
