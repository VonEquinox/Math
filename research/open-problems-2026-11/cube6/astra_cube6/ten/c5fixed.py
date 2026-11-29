from itertools import combinations,combinations_with_replacement
from collections import Counter
import numpy as np
V=[v for v in range(1,128)if v.bit_count()<=3];E=list(combinations(range(7),2))
def hits(a):return np.array([sum(a[i]for i in range(7)if v>>i&1)==1 for v in V],dtype=np.int16)
def rotate(a):return tuple(a[(i-1)%5]if i<5 else a[i]for i in range(7))
def orbit(a):
 o=[a];b=rotate(a)
 while b!=a:o.append(b);b=rotate(b)
 return tuple(o)
def comp(n,h):
 if h==1:yield(n,);return
 for j in range(n+1):
  for t in comp(n-j,h-1):yield(j,)+t
allcols={tuple(1-j for j in t)for t in comp(5,7)}
cut={tuple(int(i in e)for i in range(7))for e in E}
assert cut<=allcols and len(allcols)==462
unit=allcols-cut
def split(A):
 seen=set();fix=[];long=[]
 for v in sorted(A):
  if v in seen:continue
  O=orbit(v);seen.update(O)
  (fix if len(O)==1 else long).append(O)
 assert seen==A
 return fix,long
cut1,cut5=split(cut);F,U=split(unit);assert (len(cut1),len(cut5),len(F),len(U))==(1,4,6,87)
shape=[(-3,-1,1,1,1,1,2),(-2,-2,1,1,1,1,2),(-3,-2,1,1,1,1,3),(-2,-1,0,1,1,1,2),(-1,-1,-1,1,1,1,2)]
assert all(max(Counter(a).values())<5 for a in shape) # no exceptional fixed columns
gamma=lambda a:sum(1<<j for j,v in enumerate(a)if v%2)
by={}
for o in F:by.setdefault(gamma(o[0]),[]).append(o)
assert sorted(map(len,by.values()))==[3,3] and len(by)==2
def vlist(ad):
 return np.array([sum((hits(a)for a in o),np.zeros(63,np.int16)) for o in ad],dtype=np.int16)
ua=vlist(U);fa=vlist(F);ca=vlist(cut5);c0=vlist(cut1)[0]
reg={}
for i,x in enumerate(V):j=tuple((x>>k)&1 for k in range(7));reg.setdefault(min(orbit(j)),i)
ids=sorted(reg.values());assert len(ids)==15
assert all(np.all(u==np.array([u[reg[min(orbit(tuple((v>>k)&1 for k in range(7))))]]for v in V]))for u in [*ua,*fa,*ca,c0])
u=ua[:,ids];f=fa[:,ids];c=ca[:,ids];z=c0[ids]
u3=np.array(list(combinations_with_replacement(range(87),3)),dtype=np.int16);u2=np.array(list(combinations_with_replacement(range(87),2)),dtype=np.int16);all3=u[u3].sum(1,dtype=np.int16);all2=u[u2].sum(1,dtype=np.int16)
banks=[[F.index(o)for o in t] for t in by.values()]
fixed=[a+b for a in combinations_with_replacement(banks[0],2)for b in combinations_with_replacement(banks[1],2)]
assert len(u3)==113564 and len(u2)==3828 and len(fixed)==36
for e in [10,11]:
 alln=0;at10=0;best=0;witness=None;graphbest=[];h=25-e;totalNeed=630-32*e
 for i,j in combinations(range(4),2):
  gg=c[i]+c[j]+(z if e==11 else 0);local=0
  for q in range(h+1):
   if (h-q)%5 or 15*q+24*(h-q)<totalNeed:continue
   ns=(h-q)//5;assert ns in (2,3)
   for fc in combinations_with_replacement(range(6),q):
    fixedsize=sum(int(fa[k].sum())for k in fc)
    if fixedsize+24*(h-q)<totalNeed:continue
    off=gg+(f[list(fc)].sum(0,dtype=np.int16)if fc else 0)
    whole=(all2 if ns==2 else all3)+off;ma=whole.min(1);alln+=len(ma);at10+=int(np.count_nonzero(ma>=10));p=int(ma.argmax());local=max(local,int(ma[p]))
    if ma[p]>best:
     best=int(ma[p]);sel=(u2 if ns==2 else u3)[p];family=[*cut5[i],*cut5[j],*(cut1[0]if e==11 else ()),*(F[k][0]for k in fc),*(a for k in sel for a in U[k])];co=sum((hits(a)for a in family),np.zeros(63,np.int16));assert len(family)==25 and int(co.min())==best
     witness=(dict(Counter(map(int,co))),(i,j),tuple(fc),tuple(map(int,sel)))
  graphbest.append(local)
 print('C5',e,'systems after size bound',alln,'best on these candidates',best,'best row witness/direct',witness,'maxima on tested templates',graphbest,'tenfold',at10,flush=True)
 assert at10==0 and best==9

