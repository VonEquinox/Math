"""Independent verification of five-cut terminal residues: enumerate degrees,
3-multiple pair-codegree boxes, triangle decompositions and direct pivot-star
pair graph reconstruction (no GF2/GF3 inversion as in C++)."""
from itertools import combinations
from collections import Counter
from pathlib import Path
import sys
import numpy as np
P=Path(__file__).resolve().parent;H=np.fromfile(P/'nonedge.bin','<u8');V=[s for s in range(1,128) if s.bit_count()<=3];F=[s for s in range(1,128) if s.bit_count()==4];E=list(combinations(range(7),2));T=[tuple(i for i in range(7) if not f>>i&1) for f in F];P3=[[j for j,e in enumerate(E)if all(i in t for i in e)]for t in T];stats=Counter()
def comp(n,d):
 if d==1:yield(n,);return
 for x in range(n+1):
  for z in comp(n-x,d-1):yield(x,)+z
def neg(v,f):return -1 if (v&f).bit_count()%2 else 1
K=int(sys.argv[2]) if len(sys.argv)>2 else 7; slots=int(sys.argv[3])if len(sys.argv)>3 else 13
for line in (P/(sys.argv[1] if len(sys.argv)>1 else 'e5-typed.in')).open():
 u=list(map(int,line.split()));q,e,z=u[:3];lo=u[3:3+q];s4=[K+sum(sum(neg(v,f)for i,v in enumerate(V) if int(H[j])>>i&1)for j in lo)for f in F];s6=[0]*7
 for f,v in zip([s for s in range(1,128)if s.bit_count()==6],u[-7:]):s6[(127^f).bit_length()-1]=v
 f4=sum(s4)+24*(2*z-slots+q);A,B,C=next((a,b,c)for a,b,c in comp(e,3)if -5*a-5*b+3*c==f4 and -5*a+3*b-c==sum(s6));h=B-A-C;r=[(ss+2*h-sum(s6[i]for i in t))//4 for ss,t in zip(s4,T)];R=[sum(v for v,t in zip(r,T) if all(k in t for k in ed)) for ed in E];bm=[(sum(v for v,t in zip(r,T) if i in t)-B)%3 for i in range(7)];kp=[(s-h)//2 for s in s6]
 def qcheck(a,bd,c,cd):
  stats['triple']+=1;pp=min(range(7),key=bd.__getitem__);oth=list(set(range(7))-{pp});pv=[E.index(tuple(sorted((pp,j)))) for j in oth];pair=set(range(21))-set(pv)
  for xs in comp(bd[pp],6):
   rem=bd.copy();bb=[0]*21
   for j,v in zip(pv,xs):
    bb[j]=v
    for i in E[j]:rem[i]-=v
   if min(rem)<0:continue
   for j in pair:
    i,k=E[j];t=T.index(tuple(sorted((pp,i,k))));b0=(r[t]+sum(cd[a]for a in P3[t])-2*c[t]-bb[E.index(tuple(sorted((pp,i))))]-bb[E.index(tuple(sorted((pp,k))))])%6;bb[j]=b0;rem[i]-=b0;rem[k]-=b0
   if min(rem)<0 or any(x%6 for x in rem):continue
   # Enumerate admissible extra multiples of 6 on nonpivot pairs.
   pp2=sorted(pair)
   def rest(t):
    if t==len(pp2):
     if any(rem):return
     m={1<<i:x for i,x in enumerate(a)};m.update({(1<<i)|(1<<j):v for(i,j),v in zip(E,bb)});m.update({sum(1<<i for i in tr):v for tr,v in zip(T,c)});wt=[sum(n*neg(v,f) for v,n in m.items())for f in F];dif=[x-y for x,y in zip(wt,s4)]
     if all(v%24==0 for v in dif) and sum(v//24 for v in dif)==2*z-(slots-q) and sum(max(0,v//24)for v in dif)<=z:stats['solution']+=1
     return
    j=pp2[t];i,k=E[j]
    for v in range(0,min(rem[i],rem[k])+1,6):
     bb[j]+=v;rem[i]-=v;rem[k]-=v;rest(t+1);rem[i]+=v;rem[k]+=v;bb[j]-=v
   rest(0)
 def complete(a,bd,cd,lv,up):
  left=[2*x for x in cd];cm=lv.copy()
  for j,(i,h0) in enumerate(E):left[i]-=lv[j];left[h0]-=lv[j]
  if min(left)<0 or any(x%3 for x in left):return
  def trideg(y,c):
   if not any(y):qcheck(a,bd,c,cm);return
   j=max(range(21),key=y.__getitem__);ls=[t for t,ex in enumerate(P3)if j in ex and all(y[k] for k in ex)];n=y[j]
   if not ls:return
   for x in comp(n,len(ls)):
    yy=y.copy()
    for t,v in zip(ls,x):
     for k in P3[t]:yy[k]-=v
    if min(yy)<0:continue
    cc=c.copy()
    for t,v in zip(ls,x):cc[t]+=v
    trideg(yy,cc)
  def rec(j):
   if j==21:
    if not any(left):stats['codeg']+=1;trideg(cm.copy(),[0]*35)
    return
   i,k=E[j];m=min(up[j]-lv[j],left[i],left[k])
   for v in range(0,m+1,3):
    left[i]-=v;left[k]-=v;cm[j]=lv[j]+v;rec(j+1);left[i]+=v;left[k]+=v
  rec(0)
 slack=2*B-sum(bm)
 if slack<0 or slack%3:continue
 for bu in comp(slack//3,7):
  bd=[x+3*y for x,y in zip(bm,bu)]
  if max(bd)>B:continue
  for a in comp(A,7):
   cd=[n+k-x for n,k,x in zip(bd,kp,a)]
   if min(cd)<0 or max(cd)>C:continue
   bl=[];rt=[]
   for j,(i,k) in enumerate(E):
    u=(bd[i]+bd[k]-2*cd[i]-2*cd[k]-R[j])%3;m=max(0,cd[i]+cd[k]-C);M=min(cd[i],cd[k]);m+=(u-m)%3;M-=(M-u)%3
    if m>M:break
    bl.append(m);rt.append(M)
   if len(bl)<21:continue
   complete(a,bd,cd,bl,rt)
print(stats);assert not stats['solution'];
if K==7 and slots==13:assert stats['codeg']==5576 and stats['triple']==78
print('PASS independent direct pair-star reconstruction and codegree/triangle enumeration')
