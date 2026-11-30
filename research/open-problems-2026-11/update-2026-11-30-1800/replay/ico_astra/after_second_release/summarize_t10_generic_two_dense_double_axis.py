from replay_common import *
from itertools import product,permutations
import json
g={**globals()}
s=(R/'t10_concurrent_large_m3_canonical.py').read_text();exec(s[s.index('def bits'):s.index('X0=[]')],g)
files=('pos','neg','wall','zero','add')
Q={}
for key in files:Q[key]=json.loads((R/f't10_generic_two_dense_double_axis_{key}.json').read_text())
q=sorted({tuple(x)for z in Q.values()for x in z})
print('per real exterior rank sides/modes',{k:len(v)for k,v in Q.items()},'literal union',len(q),flush=True)
L=set()
for t,n,W1,W2,W3,W4,*C in q:
 a=tuple(sum(1<<j for j,w in enumerate((W1,W2,W3,W4))if w>>i&1)for i in range(10))
 b=min(g['encode'](C,tuple(((v&3)|((v&4)<<1)|((v&8)>>1))if x else v for v in a),y)for x in ([False,True]if t==1 else [False])for y in (False,True))
 L.add((t,n,*b))
allAtlas=json.loads((FROZEN/'rank5_all_real_graph_zeros.json').read_text())
caps=defaultdict(lambda:defaultdict(int))
for E,M,Y in allAtlas:
 w=Y[0][-1]
 if w not in (20,22,26):continue
 X=[j for j,v in Counter(j for e in E for j in e).items()if v>=2];Z=[mask(e)for e in E]
 T=set(X)
 Y=[]
 for k in range(len(T)+1):
  p=max(sum(z&i==z for z in Z)for i in map(mask,combinations(T,k)))
  Y.append(p)
 for k in range(2,28):
  caps[w][k]=max(caps[w][k],max(y+k-j for j,y in enumerate(Y[:k+1])))
print('actual endpoint capacities',dict((w,sorted(x.items()))for w,x in caps.items()),flush=True)
T=Counter();left=[];inventory=Counter();marks=[]
for t,n,a,C in sorted(L):
 h=[]
 for v in C:
  z=15
  for j in g['bits'](v):z&=a[j]
  h.append(z)
 sh=[sum(bool(u>>i&1)for u in h)for i in range(4)]
 t0=sum(bool(z)for z in h)+1
 mAB=sum(bool(z&3)for z in h)+1
 v=[]
 for w,c in caps.items():
  if n+1<w:continue
  if c[t0]<11 or c[mAB]<(10-t):continue
  if sum(min(5,c[sh[i]+1],sh[i]+1)for i in range(2))<10-t:continue
  v.append(w);inventory[t,n,w]+=1
 if v:left.append((t,n,a,C,h,sh,v));T[t,n,t0]+=1
print('raw signed profiles',len(q),'canonical',len(L),'nonempty width choices',len(left),'width-cap stage',dict(sorted(inventory.items())),flush=True)
print('remaining exact accounting by shape budget',dict(sorted(T.items())),flush=True)
(R/'t10_generic_two_dense_double_axis_stage0.json').write_text(json.dumps(left,separators=(',',':'))+'\n')
