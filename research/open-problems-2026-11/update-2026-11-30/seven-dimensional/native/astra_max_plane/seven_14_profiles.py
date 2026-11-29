"""Necessary types for a cut-free seven-cube 14-plane 5-cover; integer-only, no sufficiency claim."""
from pathlib import Path
import sys
R=Path(__file__).parent
qs=(8,28,56,35);z=(660,5,184,243);cap=8820
def enum(k=5,m=14):
 t=[tuple(map(int,l.split()[:4]))for l in (R/'seven_layer_spectra.tsv').read_text().splitlines()]
 vals=lambda a:sum(x*y for x,y in zip(a,z))
 t=[a for a in t if sum(a)<64];assert max(map(vals,t))==cap
 budget=cap*m-k*vals(qs);D=sorted([a for a in t if cap-vals(a)<=budget],key=lambda a:cap-vals(a),reverse=True)
 mx=[[max(a[j]for a in D[i:])for j in range(4)]for i in range(len(D))]
 out=[]
 def go(i,r,b,dem,v):
  if i==len(D):
   if not r and max(dem)<=0:out.append(tuple(v))
   return
  if max(x-r*y for x,y in zip(dem,mx[i]))>0:return
  d=cap-vals(D[i]);s=range(min(r,b//d if d else r)+1)if i+1<len(D)else[r]
  for c in s:go(i+1,r-c,b-d*c,tuple(x-c*y for x,y in zip(dem,D[i])),v+[c])
 go(0,m,budget,tuple(k*c for c in qs),[])
 return D,out
if __name__=='__main__':
 D,U=enum();print('types/profiles',len(D),len(U))
 for i,a in enumerate(D):print(i,a,min(u[i]for u in U),max(u[i]for u in U),sum(u[i]>0 for u in U))
 for u in U[:40]:print(u)
