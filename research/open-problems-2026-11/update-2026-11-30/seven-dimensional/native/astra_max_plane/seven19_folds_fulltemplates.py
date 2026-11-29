from four15_real_templates import E,V,C,F
from itertools import permutations
from collections import Counter
from pathlib import Path
import numpy as np,sys
def go(fn,arr,mc):
 cy=[]
 for p in permutations(range(5)):
  dep=[min((q:=sum(1<<p[j]for j in range(5)if s>>j&1)),31^q)for s in range(16)];cy.append({h:sum(1<<dep[s]for s in V if h>>s&1)for h in F})
 f=open(fn);cod=lambda r:sum(int(v)<<(16*j) for j,v in enumerate(r));L=[];full=0;tail=0;idx=[C[E.index((0,1))],C[E.index((1,2))]]
 while line:=f.readline():
  g,orb,n=map(int,line.split());l=[C[i]for i in range(10)for j in range((g>>(2*i))&3)];assert len(l)==mc;U=[tuple(map(int,f.readline().split()))for k in range(n)];full+=n*orb
  for p in cy:
   head=sorted(p[h]for h in l)
   if any(h not in head for h in idx):continue
   for h in idx:head.remove(h)
   pre=tuple(head);L+= [pre+tuple(sorted(p[h]for h in w))for w in U]
 print('expanded before unique',len(L),'raw globally',full,flush=True);A=np.array(L,dtype=np.uint16);A=np.unique(A,axis=0);assert A.shape[1]==14;print('fixed survivor templates',A.shape,flush=True);np.save(arr,A)
if __name__=='__main__':go(sys.argv[1],sys.argv[2],int(sys.argv[3]))
