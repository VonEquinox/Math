import json,re
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
L=F(11,30)
A=json.loads(Path(__file__).with_name('fu_family_source_table.json').read_text())

def expression(s):
    c,x,y=F(0),0,0
    for t in re.findall(r'[+-]?[^+-]+',s):
      if t[-1] in 'xy':
        n=t[:-1]
        n=int(n) if n not in ('','+','-') else -1 if n=='-' else 1
        if t[-1]=='x': x+=n
        else:y+=n
      else:c+=F(t)
    return (x,y,c)

def evaluate(a,p):return a[0]*p[0]+a[1]*p[1]+a[2]
def sub(a,b):return tuple(i-j for i,j in zip(a,b))
def clip(poly,form,lower):
  if not poly:return []
  res=[]
  for p,q in zip(poly,poly[1:]+poly[:1]):
    x=evaluate(form,p)-lower;y=evaluate(form,q)-lower
    if x>=0:res.append(p)
    if (x>0>y or y>0>x):
      r=x/(x-y)
      res.append(tuple(a+r*(b-a) for a,b in zip(p,q)))
  return list(dict.fromkeys(res))

def cut(poly,e):
  v=[evaluate(e,p) for p in poly]
  lo,hi=min(v),max(v)
  for k in range(lo.__floor__()-1,hi.__floor__()+1):
   if lo>k+L or hi<k:continue
   b=clip(poly,e,F(k))
   a=clip(b,tuple(-v for v in e),-k-L)
   if a:yield a

def widthpolys(row):
 sq=[(F(0),F(0)),(F(1),F(0)),(F(1),F(1)),(F(0),F(1))]
 for starts in product(range(4),repeat=2):
  pieces=[sq]
  for family,start in zip(row,starts):
   for i in range(4):
    if i==start:continue
    pieces=[p for s in pieces for p in cut(s,sub(family[i],family[start]))]
  for p in pieces:yield p

def width(S):
 q=sorted({v%1 for v in S})
 if len(q)!=4:return None
 return 1-max(b-a for a,b in zip(q,q[1:]+[q[0]+1]))
def distinct(R,p):return all(width([evaluate(a,p) for a in s]) is not None for s in R)

surv=[]
for ix,line in enumerate(A):
 if ix==0:continue
 seen=set()
 for g in (1,5,7,11):
  vals=[expression(s) for s in line]
  vals=[(x,y,c*g%1) for x,y,c in vals]
  row=((0,0,F(0)),*vals[:3]),((0,0,F(0)),*vals[3:])
  if row in seen:continue
  seen.add(row)
  polys=[]
  for p in widthpolys(row):
   ctr=tuple(sum(e)/len(p) for e in zip(*p))
   if distinct(row,ctr): polys.append(p);continue
   if any(distinct(row,t) for t in p):polys.append(p)
   else:
    # A finite union of coincidence lines may contain the centroid by chance.
    # Prove this entire cell degenerate only if one coincidence relation holds identically.
    degenerate=any(all(evaluate(sub(a,b),t)%1==0 for t in p) and
                  len({evaluate(sub(a,b),t) for t in p})==1
                   for s in row for i,a in enumerate(s) for b in s[:i])
    if not degenerate:polys.append(p)
  if polys:
   print(ix+1,'g',g,'table',line,'polys',len(polys), 'x',sorted(set((min(e[0] for e in p),max(e[0] for e in p)) for p in polys)))
   for p in polys:
    surv.append((ix+1,g,row,p))
print('SURVIVING ROW NUMBERS', sorted(set(a[0] for a in surv)), 'pieces',len(surv))
