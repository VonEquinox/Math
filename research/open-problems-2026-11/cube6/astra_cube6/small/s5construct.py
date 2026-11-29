from itertools import *
from pathlib import Path
from collections import Counter
from math import comb
import numpy as np,sys
from scipy.optimize import milp,Bounds,LinearConstraint
import json
p=Path(__file__).parent
t=[list(map(int,l.split())) for l in open(p.parents[1]/'astra_clifton4/real_orbits5.tsv')];classes=set()
for d,*vs in t:
 c=vs[:-1];classes.add((d,tuple(sorted(c+[2*d-sum(c)]))))
# original 5 points (0..31); row group S6 acts on unordered split choose lex smaller masks.
S=[s for s in range(1,32)]
cols=sorted((d,v) for d,w in classes for v in set(permutations(w)))
A=np.array([[int(sum(v[j] for j in range(5) if x>>j&1)==d) for d,v in cols] for x in S],dtype=int)
print('planes',len(cols),flush=True)
def cyc(*cs):
 g=list(range(6))
 for c in cs:
  for i,j in zip(c,c[1:]+c[:1]):g[i]=j
 return tuple(g)
def orbit(T,gs,fun):
 ix={s:i for i,s in enumerate(T)};ar=[[ix[fun(s,g)] for s in T] for g in gs];seen=set();L=[]
 for i in range(len(T)):
  if i in seen:continue
  o=[i];seen.add(i)
  for j in o:
   for m in ar:
    q=m[j]
    if q not in seen:seen.add(q);o.append(q)
  L.append(o)
 return L
def sm(x,g):
 z=sum(1<<g[j] for j in range(6) if x>>j&1);return z^63 if z&32 else z
def part(a,n):
 if n==0:yield []
 for j in range(1,min(a,n)+1):
  for z in part(j,n-j):yield [j]+z
gr=[]
for pa in part(6,6):
 k=0;bs=[]
 for n in pa:bs.append(tuple(range(k,k+n)));k+=n
 gr.extend([[cyc(*bs)],[cyc(b) for b in bs],[cyc((b[i],b[i+1])) for b in bs for i in range(len(b)-1)]])
todo=set(range(4,16));known={}
for gg in sorted(gr,key=lambda x:-len(x)):
 os=orbit(S,gg,sm);oc=orbit(cols,gg,lambda c,g:(c[0],tuple(c[1][i] for i in g)));M=np.stack([A[[r[0] for r in os]][:,o].sum(1) for o in oc],axis=1);sz=np.array(list(map(len,oc)))
 for k in todo.copy():
  m=(137*k+59)//60;keep=np.flatnonzero(sz<=m);D=np.vstack((M[:,keep],sz[keep]));res=milp(np.zeros(len(keep)),integrality=np.ones(len(keep)),bounds=Bounds(0,m//sz[keep]),constraints=LinearConstraint(D,[k]*len(os)+[m],[np.inf]*len(os)+[m]),options={'time_limit':.35})
  if res.x is not None:
   xx=np.zeros(len(cols),dtype=int)
   for j,v in zip(keep,np.rint(res.x).astype(int)):xx[oc[j]]=v
   assert min(A@xx)>=k and xx.sum()==m
   (p/f'n5-{k}-{m}.json').write_text(json.dumps([[d,list(v[:5]),int(x)] for (d,v),x in zip(cols,xx) if x]));print('n5',k,m,flush=True);todo.remove(k)
 if not todo:break
