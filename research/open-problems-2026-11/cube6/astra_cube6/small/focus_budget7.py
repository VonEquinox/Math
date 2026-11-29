"""Focus on a whole exact nonunit-count/deficit class, never sample cases."""
import json,numpy as np,sys
from pathlib import Path
from collections import Counter
n,cap=int(sys.argv[1]),int(sys.argv[2]);fn=sys.argv[3];lo=int(sys.argv[4]) if len(sys.argv)>4 else 0
s=json.load(open('sig6-7.json'));t=np.array(s['types']);loss=60-t@np.array([10,2,1]);sel=loss>0;Q={int(e):np.array(q,dtype=np.int16) for e,q in s['options'].items() if q}
G={int(a[0]):int(a[2]) for l in open('six7.graphs') if(a:=l.split())};dead={int(l.split()[0]) for l in open('six7-feas0.log') if ' cert 1 ' in l};W={int(a[0]):list(map(int,a[2:])) for l in open('warm7.ids') if(a:=l.split())};X={}
for e,A in Q.items():X[e]=(A[:,sel].sum(1),51-A@loss)
OO=Counter()
with open(fn,'w') as f:
 for l in open('boxes7.ids'):
  g,na,nb,*orig=map(int,l.split());assert nb==len(orig)
  if g in dead:continue
  p=Path(f'pool7-24/g{g}.json');st=W.get(g,json.loads(p.read_text())['remaining'] if p.exists() else orig);num,ww=X[G[g]]
  sl=[]
  for i in st:
   if num[i]==n:
    OO[int(ww[i])]+=1
    if lo<=ww[i]<=cap:sl.append(i)
  print(g,len(sl),*sl,file=f)
print('spare weight histogram over all current whole graph + profile filters:',dict(sorted(OO.items())),'selected',sum(c for w,c in OO.items() if lo<=w<=cap))
