"""Fourier feasibility of exactly two genuine cut rows in 5D 18-sheet sevenfold cover. Enumeration includes all actual real columns through maximal-noncut-or-wedge enlargement, not just unit normals; high-pass leaves still do NOT establish a geometric solution."""
from five7_cut_frontier import *
from itertools import combinations_with_replacement as ct
from collections import defaultdict
def run():
 A,C,H=gen();r=range(1,32);sig=np.array([[(1,-1)[(s&f).bit_count()%2]for f in range(64)if f.bit_count()==4]for s in r],dtype='int16');pp=np.array([1-2*(s.bit_count()%2)for s in r]);hp=A@pp;sz=A.sum(axis=1);orb={tuple([d,*sorted(v)]):i for i,(d,*v)in enumerate(H)if sum(A[i])<12};types=sorted(set((12-int(sz[i]),int(hp[i]))for i in orb.values()));profiles=[]
 def go(ids,last,fee,hh):
  if abs(7+hh)<=7-fee:profiles.append(tuple(ids))
  for j in range(last,len(types)):
   a,b=types[j]
   if a+fee<=7:go(ids+[j],j,fee+a,hh+b)
 go([],0,0,0);profiles=[[types[j] for j in t]for t in profiles];print('residual feasible low-type lists',profiles,flush=True)
 assert all(len(v)<=1 for v in profiles)
 def cand(E,s6):
  from itertools import product,islice
  b=(E+s6)//2;nn=E-b
  if 2*b!=E+s6 or not 0<=b<=E:return
  get=iter(product(ct(np.flatnonzero(pp==1),b),ct(np.flatnonzero(pp<0),nn)))
  while True:
   z=list(islice(get,700))
   if not z:return
   ix=np.array([j+k for j,k in z],dtype='uint8').reshape(-1,E);yield sig[ix].sum(axis=1),ix
 total=0;examples=[]
 for t in profiles:
  if t:
   (loss,h),=t;I=sorted({i for v,i in orb.items()if sz[i]==12-loss and hp[i]==h})
  else:
   # 7 extra even pairs, sum of their 15 quartic characters -7; baseline 15*7=105, difference -112 not divisible by 12.
   assert all(sig[i].sum()==-1 for i in np.flatnonzero(pp==1)) and (-7-15*7)%12!=0;print('all dense: strict total fourth residue',flush=True);continue
  E=7-loss
  for j in I:
   eh=A[j]@sig;m=15;fi=pa=0
   for Y,ix in cand(E,7+h):
    d=Y-7-eh;ok=np.all(d%12==0,axis=1);dd=d[ok]//12;ii=ix[ok];z=dd.sum(axis=1)+m;cc=(z%2==0)&((z//2)>=np.maximum(dd,0).sum(axis=1))&(z//2<=m)
    for nn in np.flatnonzero(cc):examples.append((j,ii[nn].tolist(),int(z[nn]//2),dd[nn].tolist()))
    total+=int(cc.sum());pa+=int(cc.sum());fi+=len(dd)
   print('profile',t,'representative',j,'fine',fi,'count-and-positivity',pa,flush=True)
 assert total==0;print('PASS total genuine high systems',total,flush=True)

if __name__=='__main__':run()
