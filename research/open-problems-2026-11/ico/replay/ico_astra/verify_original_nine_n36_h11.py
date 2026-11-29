"""Independently close all original nine-axis maps with 36 elementary circuits and exactly ELEVEN short circuits, not the whole 36 layer. H=11 forces all short circuits genuinely fail. Mixed 2-slot+10 true 3-slots is separately reconstructed with no 1D normal fake for the 2-slot. Duplicated identifiers between N levels are never used in an atlas transfer; full source row equality is required."""
from original_n39_ledger import *
from pathlib import Path
from collections import Counter
import subprocess,sys
def audit():
 T=h/'nine_true_top';R={int(a[0]):tuple(a[1:])for l in(h/'nine_allpure/byN/n36.dat').open()if(a:=l.split())and a[6]=='11'};N=len(R);g={int(a[0]):sum(x=='0'for x in a[4:])for l in(h/'nine_nondouble/charts.dat').open()if(a:=l.split())};status=json.load((T/'status36.json').open());Z={i for i in R if status[str(i)]};B={i for i in R if g[int(R[i][0])]<=7};U=set(R)-Z-B;sum0=len(U);seen=set()
 for pat,pref in [('h11Native36_*.log','sn36'),('gcut36_*.log','gcut36'),('blockmarks_n36_*.log','bn36')]:
  for f in T.glob(pat):
   for l in f.open():
    a=l.split()
    if not a or a[-1]!='NONE' or len(a[0].split('_'))!=3:continue
    tag,i,m=a[0].split('_');i,m=int(i),int(m)
    if tag!=pref or i not in U:continue
    if m==2047:assert a[2]=='30'and a[3]=='36';seen.add(i)
 U-=seen;nx=len(U);prev=set()
 for k in (0,1):
  X={int(q[0]):tuple(q[1:])for l in(D/f'type{k}.dat').open()if(q:=l.split())};left=set(ledger(k))-marked(D,f'e{k}')-blockcert(D,f'e{k}');left-=marked(D,'e1m')if k else set();prev|={u for j,u in X.items()if j not in left}
 U={i for i in U if R[i]not in prev};print('Raw pure 9-axis N=36,h=11',N,'source static or prior <=7 geometry',N-sum0,'direct actual mandatory all-eleven solver completions',len(seen),'identical actual eight-incidence records',nx-len(U),'remain',len(U),sorted(U)[:80],flush=True);assert not U
 subprocess.run([sys.executable,h/'verify_original_nine_mixed36.py','--closed'],check=True);print('PASS: in a six-dimensional 11-source original with nine projective directions, the putative N=36 highest layer must have BOTH source duplicate pairs same-signed and h>=12. N=36 as a whole not excluded.',flush=True)
if __name__=='__main__':audit()
