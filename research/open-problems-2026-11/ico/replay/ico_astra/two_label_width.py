"""Union of two labels has to hit every certified geometric 10-minor, with no factor symmetry or Gale genericity."""
from prune_half import *
from collections import Counter
def gen():
 f=list((here/'half_delete').glob('*.json'));docs=[json.loads(p.read_text())for p in f];M=[set(),set()];side={0:[],1:[]}
 for o in docs:
  if not o.get('verified'):continue
  assert o['status']==20 and (here/'half_delete'/(o['type']+str(o['deleted'])+'.drat.gz')).is_file()
  T=[sum(1<<i for i in AR if o['type']!='r'or i!=o['deleted']),sum(1<<i for i in AC if o['type']!='c'or i!=o['deleted'])]
  for s in(0,1):
   for g in G:
    m=sum(1<<g[i+32*s] for i in range([32,30][s])if T[s]>>i&1);M[s].add(m)
 for s,Q in enumerate(M):
  ax=[32,30][s];Q=sorted(m for m in Q if not any(d!=m and d&m==d for d in Q));print('side',s,'inclusion-minimal sets',len(Q),'sizes',Counter(x.bit_count()for x in Q),flush=True)
  for k in range(1,7):
   acc=[];orb=Counter();left=set()
   for z in combinations(range(ax),k):
    x=sum(1<<i for i in z)
    if all(m&x for m in Q):left.add(x)
   while left:
    m=min(left);o={sum(1<<g[i+32*s] for i in range(ax)if m>>i&1)for g in G};assert o<=left;left-=o;acc.append((m,len(o)))
   print('k',k,'transversals',sum(t for m,t in acc),'geometry representatives',acc[:25],flush=True)
   if acc:
    (here/f'two_label_shore{s}.json').write_text(json.dumps(dict(side=s,transversal_bound=k,rect_member_sets=Q,minimal_reps=acc))+'\n');break
if __name__=='__main__':gen()
