from pathlib import Path
from collections import defaultdict,Counter
import gzip,json
T=Path(__file__).resolve().parent/'nine_true_top'
U=set(json.load((T/'pending37_final.json').open()));J={int(k):v for k,v in json.load((T/'exactstatus37.json').open()).items()};au=T/'audited37_remainder.json';U&=set(json.load(au.open()))if au.exists()else U;W=defaultdict(set);E=defaultdict(set)
for fn in ('exactstatus37_static.json','exactstatus37_virtual.json','exactstatus37_fourD.json'):
 if (T/fn).exists():J.update({int(i):v for i,v in json.load((T/fn).open()).items()})
for pre,glob,a in [('end37','end37_*.log',E),('rth37','routeHi37_*.log',E),('rout37','routeTrue37_*.log',E),('met37','metricTrue37_*.log',E),('aw37','adaptive37_*.log',W),('sns37','../ten_nine/k6Signs37.log',E),('sn37','h11Native37_*.log',E),('xs37','exactstatus37_*.log',E),('xs37','fused*37*.log',E),('bn37','blockmarks_n37_*.log',W),('n37','exactmarks_n37_*.log',W)]:
 for d in T.glob(glob):
  for l in d.open():
   q=l.split()
   if not q or q[-1]!='NONE' or not q[0].startswith(pre+'_'):continue
   _,i,m=q[0].split('_');a[int(i)].add(int(m))
L={i:[m for m in J[i]if m not in E[i]and not any(m&w==w for w in W[i])]for i in U if i in J};out=sorted((U-set(L))|{i for i,m in L.items()if m});print('N37 simple same-source live ledger: raw 6497 excluded',6497-len(out),'pending',len(out),'outstanding literal marked branches',sum(map(len,L.values())),flush=True);(T/'live37.json').write_text(json.dumps(out));(T/'fused_status37.json').write_text(json.dumps({i:m for i,m in L.items()if m},separators=(',',':')))
