"""Exact local-relations kernel followed by finite field flat enumeration. Any set of vertex blocks attaining full rank modulo p attains full rank over Q(phi), so this rigorously *upper bounds* real support sizes, even if reduction merged flats."""
from gale_full_vertex_space import prep
from refined_cnf import *
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
import sys,json
p=65521;g=next(s for s in range(p)if(s*s-s-1)%p==0)
def val(x):
 a,b=map(F,x);return (a.numerator*pow(a.denominator,-1,p)+g*b.numerator*pow(b.denominator,-1,p))%p
def go(n):
 S,B,W=prep(n);H=[[val(x)for x in h]for h in W];m=len(H);D=len(H[0]);all0=(1<<m)-1;cache={};seen={0};todo=[0];out=[]
 def lin(z,Q):
  z=z[:]
  for i,w in Q:
   if z[i]:
    t=z[i];z=[(a-t*b)%p for a,b in zip(z,w)]
  return z
 def close(a):
  if a in cache:return cache[a]
  bas=[]
  for i,z in enumerate(H):
   if a>>i&1:
    y=lin(z,bas)
    if not any(y):continue
    j=next(k for k,t in enumerate(y)if t);h=pow(y[j],-1,p);bas.append((j,[(k*h)%p for k in y]));bas.sort()
  c=all0 if len(bas)==D else sum(1<<j for j,h in enumerate(H)if not any(lin(h,bas)));cache[a]=c;return c
 while todo:
  a=todo.pop()
  if a:out.append((all0^a,sum(1<<j for j,z in enumerate(B)if not(z&~a))))
  for b in B:
   if b&~a:
    aa=close(a|b)
    if aa!=all0 and aa not in seen:seen.add(aa);todo.append(aa)
 hist=Counter(c.bit_count()for a,c in out);maxc=max(hist)
 print('certified modular prime',p,'phi',g,'span dimension',D,'nonzero incidence-closure family',len(out),'label possible target support counts',dict(sorted(hist.items())),'MAX',maxc,flush=True)
 (here/f'full_vertex_space{n}_mod.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':go(int(sys.argv[1]))
