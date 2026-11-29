"""Native six-cube eighteen sevenfold surfaces: all-real cut-number layer profiles and rigorous fourth/sixth Fourier pigeonhole bounds."""
from pathlib import Path
import sys
from itertools import combinations
from collections import Counter,defaultdict
import numpy as np
P=Path(__file__).parent;C=[tuple(map(int,l.split()))for l in (P.parent/'astra_cube6/small/classes.txt').read_text().splitlines()];assert len(C)==243
# In addition to all maximal noncuts use the one primitive wedge class, so the cut number is that of the original rows, not a chosen maximalization.
C.append((2,0,0,0,0,0,1,1,2));E=[(i,j)for i in range(7)for j in range(i+1,7)];mat=np.array([[s>>i&1 for i in range(7)]for s in range(1,64)]);V=[min(s.bit_count(),7-s.bit_count())for s in range(1,64)]
H=defaultdict(list);layer=np.array([np.array(V)==i for i in (1,2,3)]);ys=np.array([5,1,3]);cs=np.array([2,10,20]);need=np.array([49,147,245]);Ms=[np.array([[1-2*((s&f).bit_count()%2)for s in range(1,64)]for f in range(128)if f.bit_count()==w])for w in(4,6)];W=[]
for i,(d,w,*a)in enumerate(C):
 h=mat@a==d;s=tuple(map(int,layer.astype(int)@h));W.append([M@h for M in Ms]);H[s].append(i)
cut=(2,10,20);B=(3,9,12);T=(0,6,18)
def go(p,out):
 t=18-p;D=60*t+int(ys@(p*cs-need));assert D==-47+20*p
 S=sorted([s for s in H if s!=cut and 60-ys@s<=D],key=lambda s:(ys@s,s));A=np.array(S);M=np.maximum.accumulate(A[::-1],axis=0)[::-1];L=60-A@ys;c=[(np.max(np.stack([np.cumsum(np.sort(W[i][0])[::-1]) for i in H[s]]),axis=0),min(W[i][1].min()for i in H[s]),max(W[i][1].max() for i in H[s]),min(W[i][1].max()for i in H[s]),max(W[i][1].min()for i in H[s]))for s in S]
 st=Counter();counts=[];sol=[];bo=S.index(B);to=S.index(T)
 def visit(ex):
  st['layer']+=1;ev=sum(ex);lo=sum(c[i][1]*v for i,v in sol);hi=sum(c[i][2]*v for i,v in sol)
  if any(lo-c[i][1]+c[i][3]>ev-7 or hi-c[i][2]+c[i][4]<-7-ev for i,v in sol):return
  st['six']+=1;co=dict(sol);b=co.get(bo,0)-co.get(to,0)
  if b>0:
   ar=sum((c[i][0]*n for i,n in sol if i not in (bo,to)),start=np.zeros(35,dtype=int));nn=np.arange(1,36); ok=ar>=(24-7-ev)*nn
   if np.max(np.floor_divide(ar[ok]+(7+ev)*nn[ok],24),initial=0)<b:return
  st['four']+=1;counts.append((tuple(map(int,ex)),[(S[i],v)for i,v in sol]))
 def dfs(i,rem,ex,D):
  if np.any(ex+rem*M[i]<0):return
  m=rem if not L[i]else min(rem,D//L[i]);low=rem if i==len(S)-1 else 0
  for n in range(low,m+1):
   z=ex+n*A[i]
   if n:sol.append((i,n))
   if i+1==len(S):
    if min(z)>=0:visit(z)
   else:dfs(i+1,rem-n,z,D-n*L[i])
   if n:sol.pop()
 dfs(0,t,p*cs-need,D);print('p',p,'cost budget',D,'signature types',len(S),'result',st,flush=True)
 import json
 Path(out).write_text(json.dumps(counts,separators=(',',':'))+'\n')
if __name__=='__main__':go(int(sys.argv[1]),sys.argv[2])
