"""Replay all exhaustive status choices with known static true-contraction and two-square obstructions. Exact numerical-negative searches need finish only the survivor status orbits. Unlike a weak lower-marker proof, never drop supersets in this exact-true pass."""
from original_exact_true_marks import *
from nine38_exact_status import H0
T=h/'nine_true_top'
def build():
 P=set(json.load((T/'pending38_final.json').open()));orig={int(i):a for i,a in json.load((T/'exactstatus38.json').open()).items()};P&=set(orig);tab=h/'nine_allpure/byN/n38.dat';L=[l for l in tab.open()if int(l.split()[0])in P];r0={int(l.split()[1])for l in L};r={i:list(map(int,l.split()[2:]))for i,l in enumerate((h/'nine_one_opp/rankcharts.dat').open())if i in r0}
 s=inspect.getsource(c.run);a=s.index(" O=h/");b=s.index(";T=list(combinations",a);s=s[:a]+' R=rank'+s[b:];s=s.replace("for l in (O/f'reduced{tag}.dat').open():","for l in records:");s=s.replace('result={};cnt=Counter()','result={};cnt=Counter();goodD={}').replace('MT=set();','goodD[i]=[];MT=set();').replace("cnt0[status or 'survive']+=1","cnt0[status or 'survive']+=1\n    if not status:goodD[i].append([SM[j]for j in f])");s=s[:s.index(" (O/f'contract{k}.json').write_text")]+' return goodD\n';env=c.__dict__|dict(rank=r,records=L);exec(s,env);GO=env['run'](8)
 X=json.load((T/'run38.json').open());ret={};ct=Counter()
 for i,m,n,ng,*v in X:
  if i not in P or i in ret:continue
  q=v[0].split();C=list(map(int,q[2:2+n]));G=[list(map(int,y.split()))for y in v[1:1+ng]];by={}
  for f in orig[i]:
   allm={f};old=set()
   while old!=allm:
    old=allm.copy()
    for z in old:
     for g in G:allm.add(sum(1<<g[j]for j in range(n)if z>>j&1))
   assert not set(by)&allm
   for z in allm:by[z]=f
  good={sum(1<<C.index(z)for z in l)for l in GO[i]};assert good<=set(by);Z={by[z]for z in good};assert all(z in good if by[z]in Z else z not in good for z in by);ret[i]=sorted(Z);ct[len(orig[i]),len(Z)]+=1
 (T/'exactstatus38_static.json').write_text(json.dumps(ret,separators=(',',':')));print('PASS all genuine failure subsets after static contractions incl singleton, incompatible opposite target rows and actual two-squares. No superset pruning. Sources',len(ret),'native alternatives',sum(map(len,ret.values())),'from',sum(len(orig[i])for i in ret),'hist',dict(sorted(ct.items())),flush=True)
if __name__=='__main__':build()
