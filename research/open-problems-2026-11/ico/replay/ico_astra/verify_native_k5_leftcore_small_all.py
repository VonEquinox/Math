"""Every low-offset case from first principles, target-first marking with
true positive real coordinates and a linear signed cycle whenever present.
One/both source heights at a projected apex are NOT required to contain any
actual native right coordinate; only the ten observed rays supply such marks."""
from verify_native_k5_leftcore_sevenmarks import valid,ap,fs,Q,mem
from pathlib import Path
from itertools import product,combinations
from subprocess import check_output,DEVNULL
p=Path(__file__).resolve().parent;t=p/'nativeGraph/cal2';all12=set(range(12));E=all12-set(ap);bin='/tmp/ico9sixpure/coldLeft'
for n,m,ax,k in[(2,7,1,11),(3,4,1,9),(3,4,1,10),(3,4,2,10)]:
 cand=0;partial=0;fp=0;alive=0;ct=0
 for Ap in combinations(ap,ax):
  need=E|set(Ap);missap=set(ap)-set(Ap)
  for T in combinations(sorted(need),k):
   mask=sum(1<<u for u in T);ct+=1
   s=check_output([bin,t/'leftCoreCycles.dat',t/'leftMarkCell.dat',str(n),str(m),str(mask)],stderr=DEVNULL,text=True)
   for line in s.splitlines():
    w=line.split();M0=list(map(int,w[4:]));cand+=1
    if n==2:alive+=1;continue
    x=sorted(need-set(T));M=M0+x+[-1]*(2-len(x));assert len(M)==14
    if not valid(M,{}):continue
    partial+=1
    if not missap:alive+=1;continue
    apex=next(iter(missap));fa=fs^Q[apex];demand=[sum(1<<y for y in u)for nu in(1,2)for u in combinations(list(mem(fa)),nu)if sum(not(q&sum(1<<y for y in u))for q in Q)>=2];ix=[i for i,v in enumerate(M)if v<0];assert len(ix)==3
    for A in product(demand,repeat=3):
     if A[0]|A[1]|A[2]!=fa:continue
     fp+=1;alive+=valid(M,dict(zip(ix,A)))
 assert not alive,(n,m,ax,k,cand,partial,fp,alive);print('PASS low signed height split',n,m,'apices',ax,'marks',k,'mask instances',ct,'all target-first graphs',cand,'before extra faces',partial,'examined further face assignments',fp,'remaining',alive,flush=True)
