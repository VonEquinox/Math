"""Fix the true singleton and all ordinary pair margins of the h5 optimum, but now allow new triple hits outside its old upper box. Enumerate full labelled upward-transfer distance exactly, not numbers of replacement hyperplanes."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement
from collections import Counter
from functools import lru_cache
import numpy as np,sys,json
p=Path(__file__).resolve().parent;I=range(7);P=list(combinations(I,2));T=list(combinations(I,3));q=(0,1);pq=P.index(q);R=[tuple(map(int,l.split()[1:]))for l in(p.parent.parent/'height_spectrum/h5.txt').read_text().splitlines()[1:]];f=lambda s:sum(sum(r[i]for i in s)==1 for r in R);base=np.array([f(t)-13 for t in T],dtype='int16');pre=np.array([f(e)-13 if e!=q else 0 for e in P],dtype='int16');assert base.sum()==19 and pre.sum()==3;G=np.array([[int(i in t)for i in I]for t in T],dtype='int16');DG=np.array([[int(i in e)for i in I]for e in P],dtype='int16');pd=pre@DG;bd=base@G;Q=np.array([int(i in q)for i in I]);pool=[j for j,w in enumerate(base)for _ in range(w)]
stars=[sum(1<<j for j,e in enumerate(P)if i in e)for i in I];pt=lambda i,j:1<<P.index(tuple(sorted((i,j))));K=(1<<21)-1
JS=np.array([sum(pt(i,j)for i,j in combinations(s,2))^stars[s[0]]^stars[s[1]]^stars[s[2]]for s in T],dtype=np.int32);root=0
for j,n in enumerate(base):
 if n&1:root^=int(JS[j])
def icount(U,t):return int(np.count_nonzero((t>(-1))&(U%2==1)))
@lru_cache(2)
def negs(ban,n):
 avail=tuple(j for j in pool if j not in ban);seq=sorted(set(combinations(avail,n)));x=np.array(seq,dtype='int16');return seq,G[x].sum(axis=1),np.bitwise_xor.reduce(JS[x],axis=1)
for h,r in [tuple(map(int,x.split(':')))for x in sys.argv[1].split(',')]:
 shapes=[]
 for a in range(6):
  for b in range(16):
   for c in range(6):
    for e in range(8):
     if 6*a+2*b+7*c+4*e!=30-h:continue
     y0=27-4*a-3*(b+c)-2*e;z0=32-a-b-c-e-y0
     if max(0,-z0)>y0//2:continue
     C0=130-a-5*c-6*e-3*y0-6*z0;shapes.append((a,b,c,e,C0))
 sub=sys.argv[2];out=p/f'h5-uprate-h{h}-r{r}-{sub}.jsonl';res=Counter();nt=0;negcount=0
 with out.open('w')as wr:
  for plus in sorted(combinations_with_replacement(range(35),r),key=lambda P:tuple(sorted(j for j in set(P)if base[j]))):
   
   if len(set(plus))!=int(sub):continue
   ban=tuple(sorted(j for j in set(plus)if base[j]));am=2*(h-5)+r;seq,D,B=negs(ban,am);nt+=len(seq);tdeg=bd+G[list(plus)].sum(axis=0)-D;partial=root^int(np.bitwise_xor.reduce(JS[list(plus)],initial=0));pm=0
   for ei,n in enumerate(pre):
    if (n-(13-h)*(ei==pq))%2:pm^=1<<ei
   partial^=pm
   for a,b,c,e,C0 in shapes:
    v=pd-tdeg-(13-h)*Q-C0;A=v%5;good=A.sum(axis=1)==a;res['5res']+=int(good.sum());U=(v-A)//5;neg=np.maximum(0,-U).sum(axis=1);odd=((U>0)&((U%2)==1)).sum(axis=1);good&=(neg<=c)&(neg+odd<=b+2*c)
    if not b and c==1:good&=(neg+odd>0)
    for ii in np.flatnonzero(good):
     ss=partial^int(B[ii]);sa=tuple(map(int,A[ii]));su=tuple(map(int,U[ii]));s=ss^((K if (int(pre.sum())+h-13+29-2*h+b+c)%2 else 0))
     for i,n in enumerate(sa):
      if n%2:s^=stars[i]
     res[a,b,c,e]+=1;wr.write(json.dumps([list(plus),seq[ii],a,b,c,e,sa,su,s],separators=(',',':'))+'\n')
 print('TRANSFER all labelled target profiles h,r',h,r,'count',nt,'all valid possible high shapes',len(shapes),'passed',res,flush=True)
 negs.cache_clear()
