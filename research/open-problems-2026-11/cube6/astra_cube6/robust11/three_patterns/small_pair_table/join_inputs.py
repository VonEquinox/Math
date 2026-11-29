from pathlib import Path
import json
p=Path(__file__).resolve().parent;s=p.parents[2]/'small';z=p.parent/'positive_real_spectrum'
def obtain(f):
 o=json.loads(f.read_text())
 if 'planes'in o:return o['planes']
 if 'hyperplanes'in o:return[(v['b'],v['a']+[2*v['b']-sum(v['a'])])for v in o['hyperplanes']]
 return [(1,[1-int(v)for v in c])for c,u in o.items()for _ in range(u)]
A=[obtain(z/'free-k6-m15.json'),obtain(p/'level-split-native-6-15-q2.json')];B=[obtain(s/'upper-7-18-affine.json'),obtain(s/'upper-7-18-weight1.json')]
with(p/'join6x7.input').open('w')as f:
 for j,a in enumerate(A):
  for t,b in enumerate(B):
   print(len(a),len(b),file=f)
   for d,c in a+b:print(d,*c,file=f)
