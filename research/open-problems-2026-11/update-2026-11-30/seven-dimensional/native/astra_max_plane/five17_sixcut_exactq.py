"""Can 17 sheets/7-cover in five dimensions with exactly six true cuts have two severe noncuts? Explicit 15-quartic integer residue and remaining nine dense support slots. No symmetry imposed on the covering; only the first low row is put into canonical coordinates."""
from itertools import combinations,combinations_with_replacement as mr
from collections import defaultdict,Counter
from five7_cut_frontier import gen
import numpy as np
A,C,H=gen();sz=A.sum(1);ch=np.array([(-1)**s.bit_count()for s in range(1,32)]);X=np.array([[(-1)**(s&u).bit_count()for u in range(1,64)if u.bit_count()==4]for s in range(1,32)],dtype=np.int8);ev=np.flatnonzero(ch==1);od=np.flatnonzero(ch==-1);V=A@X;t=A@ch;p12=12**np.arange(15,dtype=np.int64);S=defaultdict(list);K=defaultdict(list)
for i in np.flatnonzero(sz<=10):S[(H[i][0],tuple(sorted(H[i][1:])) )].append(i)
cls=sorted(S)
for j,a in enumerate(cls):
 i=S[a][0]
 for b in cls[j:]:
  I=np.array(S[b]);E=int(sz[i]+sz[I[0]]-13);top=int(7+t[i]+t[I[0]])
  if abs(top)>E or (top+E)%2:continue
  R=7+V[i]+V[I];keys=R%12@p12
  for q,kk in zip(I,keys):K[E,top].append((int(kk),int(i),int(q)))
def sets(Z,n):
 if not n:return np.zeros((1,15),dtype=np.int8)
 R=np.array(list(mr(Z,n)),dtype=np.int8);return np.einsum('ijk->ik',X[R],dtype=np.int8)
total=0;npass=0
for (e,top),rows in sorted(K.items()):
 pp=sets(ev,(e+top)//2);nn=sets(od,(e-top)//2);m=defaultdict(list)
 for k,i,q in rows:m[k].append((i,q))
 mm=0;ss=0
 for h in nn:
  E=pp+h;w=(E%12)@p12
  for j,k in enumerate(w):
   if int(k)not in m:continue
   for i,q in m[int(k)]:
    z=(E[j]-7-V[i]-V[q])//12;mm+=1
    if sum(abs(z))<=9 and (sum(z)-9)%2==0:
     ss+=1
     if n_pass:=not(npass+ss-1):print('first possible',e,top,i,q,E[j].tolist(),z.tolist(),flush=True)
 print('E/top',e,top,'lowpairs',len(rows),'excess',len(pp)*len(nn),'quartic',mm,'nine-slot',ss,flush=True);total+=mm;npass+=ss
print('TOTAL quartic',total,'final nine-slot',npass,flush=True)
