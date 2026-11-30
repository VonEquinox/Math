import json,itertools,subprocess
from pathlib import Path
from collections import Counter
p=Path(__file__).resolve().parent
S=json.loads(subprocess.check_output(['node',p/'nontransverse_m3_T4_contracted.js']))
assert len(S['r'])==880
Q={}
from itertools import permutations,product
ix=[0]*1024
PP=[]
for t in permutations((0,1,2)):
 for m in product((0,1),repeat=3):
  for sw in (0,1):
   p0=list(t)
   for k in ((0,2,1)if sw else (0,1,2)):
    p0.extend([3+2*k+m[k],4+2*k-m[k]])
   p0.append(9)
   out=[0]*1024
   for r in range(1,1024):
    b=r&-r;out[r]=out[r^b]|(1<<p0[b.bit_length()-1])
   PP.append((p0,sw,out))
for n,A,C,B,sh,tag in S['r']:
 def alt(p0,sw,out):
  V=[0]*10
  for i,j in enumerate(p0):
   k=A[i]
   if sw:k=(k&9)|((k&2)<<1)|((k&4)>>1)
   V[j]=k
  return (tuple(V),tuple(sorted(out[q]for q in C)))
 V,C=min(alt(*q)for q in PP)
 if (V,C) in Q:continue
 B=[]
 for q in C:
  b=15
  for j,k in enumerate(V):
   if q>>j&1:b&=k
  B.append(b)
 sh=[sum(bool(x>>i&1)for x in B)for i in range(4)]
 Q[V,C]=(n,V,C,B,sh,tag)
print('m3/T4 conservative quotient profiles orient',len(S['r']),'canonical',Counter(q[0]for q in Q.values()))
(p/'nontransverse_one_big_profiles.json').write_text(json.dumps(sorted(Q.values()),separators=(',',':'))+'\n')
