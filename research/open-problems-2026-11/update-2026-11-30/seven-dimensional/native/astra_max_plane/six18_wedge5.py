"""Exclude the three residual wedge-positive spectra independent of the five actual cuts; a wedge has no Fourier coefficient of order 4 or 6. 7 native labels, signed Walsh normalization over 63 folded points."""
from six18_cut_bands import *
from itertools import permutations,product
from math import comb
PP=list(combinations(range(7),2));TT=[tuple(i for i in range(7)if not(q>>i&1))for q in range(128)if q.bit_count()==4];ds=np.array([[s>>i&1 for i in range(7)]for s in range(1,64)])
F4=Ms[0];F6=np.array([[1-2*((s&(127^(1<<i))).bit_count()%2)for s in range(1,64)]for i in range(7)])
def arr(s,n):
 j=H[s][0];d,w,*a=C[j];obs=[tuple(a)] if n==0 else sorted(set(permutations(a)));return [(F4@(ds@v==d),F6@(ds@v==d))for v in obs]
D0=(4,4,12);E0=(5,0,10)
def comps(s,n):
 if not s:yield (0,)*n;return
 if n==1:yield(s,);return
 for i in range(s+1):
  for c in comps(s-i,n-1):yield (i,)+c
def ok(A,B,C,s4,s6):
 h=B-A-C;R=[s4[j]+2*h-s6[list(t)].sum() for j,t in enumerate(TT)]
 if any(r%4 for r in R)or any((v-h)%2 for v in s6):return 0
 R=[r//4 for r in R];bmod=[(sum(r for r,t in zip(R,TT)if i in t)-B)%3 for i in range(7)];rr=[sum(r for r,t in zip(R,TT)if i in t and j in t)for i,j in PP];k=(s6-h)//2;rem=2*B-sum(bmod)
 if rem<0 or rem%3:return 0
 for q in comps(rem//3,7):
  b=[3*x+int(z) for x,z in zip(q,bmod)]
  if max(b)>B:continue
  for a in comps(A,7):
   c=np.array(b)-a+k
   if min(c)<0 or max(c)>C:continue
   lo=[0]*7;hi=[0]*7
   for l,(i,j)in enumerate(PP):
    res=(b[i]+b[j]-2*c[i]-2*c[j]-rr[l])%3;left=max(0,c[i]+c[j]-C);right=min(c[i],c[j]);left+=(res-left)%3;right-=(right-res)%3
    if left>right:break
    lo[i]+=left;lo[j]+=left;hi[i]+=right;hi[j]+=right
   else:
    if min(2*c-lo)>=0 and min(hi-2*c)>=0:return 1
 return 0
def five():
 for e,other in [((0,6,9),(D0,D0)),((1,2,7),(E0,D0)),((0,7,7),(E0,))]:
  st=Counter()
  for s in product(*(arr(x,i)for i,x in enumerate(other))):
   s4=7+sum(x[0]for x in s);s6=7+sum(x[1]for x in s);st['all']+=1
   if max(abs(s6))>sum(e):continue
   # no positive high frame, every 4-character congruent to s4 modulo24; each negative high frame reduces by exactly 24 on one four-set.
   n=13-1-len(s);lo=np.maximum(0,(s4-sum(e)+23)//24);hi=(s4+sum(e))//24
   if np.any(hi<lo)or lo.sum()>n or hi.sum()<n:continue
   st['walsh']+=1
   if ok(*e,s4,s6):st['residue']+=1
  print('excess',e,'cases',st,flush=True)
  assert st['residue']==0
if __name__=="__main__":five()
