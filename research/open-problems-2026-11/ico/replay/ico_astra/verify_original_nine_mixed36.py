"""Complete enumeration of all 573 surviving top mixed nine-axis source charts; independent link of every ten marked triangles to the signed source record, allowing the opposite-pair defect arbitrary. A label marked here only if true; no constraint on the magnitude or normal direction of the other short support."""
from pathlib import Path
from collections import Counter
import gzip,json,sys
P=Path(__file__).resolve().parent;R=P/'nine_one_opp';D=P/'mixed36'
X={int(a[0]):a for l in(R/'reduced.dat').open()if(a:=l.split()) and a[5]=='36'};assert len(X)==573 and {a[6]for a in X.values()}=={'11'}
r=json.load(gzip.open(D/'rows.gz','rt'));assert len(r)==len(X);checks={};hit=set()
for i,m,n,_,*rec in r:
 z=rec[0].split();S=list(map(int,z[2:2+n]));assert {int(x)for x in X[i][7:]}==set(S) and n==36 and len(S)==len(set(S))
 b=sum(1<<j for j,v in enumerate(S)if v.bit_count()==3);assert b==m and m.bit_count()==10 and sum(v.bit_count()==2 for v in S)==1
 assert i not in checks;checks[i]=(z[0],m)
assert set(checks)==set(X);rev={s:i for i,(s,m)in checks.items()}
for f in D.glob('actual_*.log'):
 for l in f.open():
  a=l.split()
  if a and a[-1]=='NONE':assert a[3]=='36';hit.add(rev[a[0]])
print('Independent mixed original nine-axis top: all',len(X),'signed source rows exactly account for one 2-slot and ten compulsory 3-slot true failures. Triangle-only robust physical terminal NONE',len(hit),'remain',sorted(set(X)-hit)[:40],flush=True)
if '--closed'in sys.argv:assert hit==set(X);print('PASS N=36 fully eliminated for one opposite pair and one same-sign double; on this mixed stratum N<=35. No conclusion about the pure N=36 branch.')
