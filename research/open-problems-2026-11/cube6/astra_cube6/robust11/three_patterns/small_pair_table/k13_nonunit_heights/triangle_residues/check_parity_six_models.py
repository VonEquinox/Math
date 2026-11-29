from pathlib import Path
import sys
from collections import defaultdict
from verify_prescribed_parity import models,F
P=Path(__file__).resolve().parent
D=defaultdict(set);cnt=0
for l in open(sys.argv[1]):
 t=l.split();assert t[0]=='row';r,s=map(int,t[1:3]);a=tuple(map(int,t[3:]));assert len(a)==15 and a not in D[r,s] and sum(a)==F(r,s,6-s);D[r,s].add(a);cnt+=1
for r in range(3):
 for s in range(4):
  x=models(6,r,s);assert x==D[r,s],(r,s,len(x),len(D[r,s]),next(iter(x^D[r,s])));print('PASS n6 maps',r,s,'value',F(r,s,6-s),'exact full labelled equality set',len(x))
print('PASS all 12 prescribed cases, genuine labelled extremal vectors',cnt)
