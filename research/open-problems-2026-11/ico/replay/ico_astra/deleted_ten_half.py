'''Genuine rank-ten deletion-survival minors independently restrict every individual label in a putative 10-factorization after one outer vertex/facet omission.'''
from prune_half import *
from collections import Counter
from functools import reduce

def catalog():
 docs=[json.loads(p.read_text())for p in(here/'half_delete').glob('*.json')];T=set()
 for o in docs:
  if not o.get('verified'):continue
  assert o['status']==20 and (here/'half_delete'/(o['type']+str(o['deleted'])+'.drat.gz')).is_file()
  aa=[i for i in AR if o['type']!='r'or i!=o['deleted']];bb=[j for j in AC if o['type']!='c'or j!=o['deleted']]
  for g in G:T.add((sum(1<<g[i]for i in aa),sum(1<<g[32+j]for j in bb)))
 return T

def run(side,k):
 T=catalog();H=[(a,b)for a,b in T if not ((b if side else a)&(1<<k))];Z=[]
 for s in range(2):
  z={t[s]for t in H};Z.append(sorted(m for m in z if not any(h!=m and h&m==h for h in z)))
 print('omitted shore, id',side,k,'surviving certified paired rank10 minors',len(H),'constraints per label',list(map(len,Z)),flush=True)
 out=Path(f'/tmp/ico_ten_single_{side}_{k}.dat');out.write_text(f'{side} {k} {len(Z[0])} {len(Z[1])}\n'+' '.join(map(str,Z[0]))+'\n'+' '.join(map(str,Z[1]))+'\n');return Z
if __name__=='__main__':
 for s,k in [(1,0),(0,0),(0,1)]:run(s,k)
