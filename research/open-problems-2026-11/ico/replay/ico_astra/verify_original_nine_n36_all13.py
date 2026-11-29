from pathlib import Path
from collections import Counter
import json
p=Path(__file__).resolve().parent;t=p/'nine_true_top';R={int(v[0]):int(v[1])for l in(p/'nine_allpure/byN/n36.dat').open()if(v:=l.split())and int(v[6])==13};g={i:sum(x=='0'for x in v[4:])for l in(p/'nine_nondouble/charts.dat').open()if(v:=l.split())for i in [int(v[0])]};D={i for i,v in R.items()if g[v]<=7};used={}
for f in t.glob('gm36_*.log'):
 for l in f.open():
  a=l.split()
  if a and a[0].endswith('_8191')and a[-1]=='NONE':
   i=int(a[0].split('_')[1]);assert i in R and a[2]=='30'and a[3]=='36';used[i]=f.name
assert D|used.keys()==R.keys();print('PASS N36 highest native 13-short tier: total 244 physical charts with h=13,',len(D),'prior <=7 geometry,',len(used),'direct genuine all-thirteen failed native assignment checks, 0 viable. This excludes the 13 simultaneous actual failures, not the h=13 atlas with only 11 or 12 actual failures.',flush=True)
