import json,re
import numpy as np
from fractions import Fraction as F
from itertools import product
from pathlib import Path
A=json.loads(Path(__file__).with_name('fu_family_source_table.json').read_text())
ids=[7,9,11,12,13,14,17,19,20,22,23,24,25,27,35,36,38,39,40]
vp=[(0,1,2,3),(1,0,3,2),(2,3,0,1),(3,2,1,0)]
def terms(s):
 c,n=F(0),0
 for t in re.findall(r'[+-]?[^+-]+',s):
  if t.endswith('x'):
   q=t[:-1];n+=int(q) if q not in ('','+','-') else -1 if q=='-' else 1
  else:c+=F(t)
 return n,c

M=4096
X=(np.arange(M)+0.0001)/M
def ori(a,b,c):
 return ((b-a)%1)<((c-a)%1)
for id in ids:
 bs=A[id-1]
 for a,sgn,pi in product((1,5),(-1,1),vp):
  s=[(0,F(0))]+[terms(i) for i in bs[:3]]
  t=[(0,F(0))]+[terms(i) for i in bs[3:]]
  t=[(sgn*t[i][0],sgn*t[i][1]) for i in pi]
  AS=np.array([n*X+float(a*c) for n,c in s])%1
  AT=np.array([n*X+float(a*c) for n,c in t])%1
  s,t=np.exp(2j*np.pi*AS),np.exp(2j*np.pi*AT)
  A1=-t[0]*(t[2]-t[1])*(s[2]-s[0])+t[1]*(t[2]-t[0])*(s[2]-s[1])
  D1=s[1]*(t[2]-t[1])*(s[2]-s[0])-s[0]*(t[2]-t[0])*(s[2]-s[1])
  angle=np.angle(-D1/A1)/(2*np.pi)
  comb=np.sort(np.concatenate([AS,(AT+angle)%1],axis=0),axis=0)
  gaps=np.diff(np.concatenate([comb,comb[:1]+1],axis=0),axis=0)
  w=1-gaps.max(axis=0)
  ok=(np.abs(A1)>1e-8)&(gaps.min(axis=0)>1e-8)&(ori(*AS[:3])!=ori(*AT[:3]))
  sel=np.where(ok&(w<11/30-1e-8))[0]
  if len(sel): 
   k=sel[np.argmin(w[sel])]
   print(id,a,sgn,pi,round(w[k],10),'x',round(X[k],10),'count',len(sel),'glue',round(angle[k],10))
