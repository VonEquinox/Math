from original_n39_ledger import *
from nine36_true_h11_fast import cert as h11c
from collections import Counter
T=h/'nine_true_top';R={int(q[0]):tuple(q[1:])for l in(h/'nine_allpure/byN/n36.dat').open()if(q:=l.split())};status=json.load((T/'status36.json').open());G={int(q[0]):sum(z=='0'for z in q[4:])for l in(h/'nine_nondouble/charts.dat').open()if(q:=l.split())};pr={i for i in R if status[str(i)]};cs={i for i in R if G[int(R[i][0])]<=7};blo=blockcert(T,'n36');strong=h11c();prev=set()
for k in(0,1):
 X={int(q[0]):tuple(q[1:])for l in(D/f'type{k}.dat').open()if(q:=l.split())};rem=set(json.load((D/f'pending38_e{k}.json').open()))-blockcert(D,f'e{k}');prev|={z for i,z in X.items()if i not in rem}
P=set(R)-pr-cs-blo-strong;P={i for i in P if R[i]not in prev};W=T/'exactstatus36.json'
if W.exists():
 import nine36_joint_status_ledger as x
 P-=x.collect()[1]
print('nine original pure N36 source-linked',len(R),'current remain',len(P),'closed',len(R)-len(P),'by h',dict(sorted(Counter(int(R[i][5])for i in P).items())),'native branches static/block/h11 terminal',len(pr),len(blo),len(strong),'pre-existing <=7',len(cs),flush=True);(T/'pending36_final.json').write_text(json.dumps(sorted(P)))
