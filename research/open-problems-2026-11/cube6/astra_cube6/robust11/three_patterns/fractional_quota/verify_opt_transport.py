"""Does not use or enumerate any LP catalog; regenerates native incidences. Sharpness lower bound is mark mass>=1 and harmonic net=w."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from math import factorial,comb
import json,sys
p=Path(__file__).resolve().parent
for n in range(3,int(sys.argv[1])+1):
 N=n+1
 for s in range(1,N//2+1):
  f=p/f'transport-n{n}-s{s}.json';data=json.loads(f.read_text());b=N-s;qmask=(1<<s)-1;delta={(i,j):Q(0)for i in range(s+1)for j in range(b+1)};pos=Q(0);neg=Q(0)
  for C,w0 in data['primal']:
   w=Q(w0);assert len(C)==N and sum(C)==2 and max(C)<=1 and all(type(a)==int for a in C)
   if w>0:assert sum(C[:s])==1;pos+=w
   else:assert w<0 and sum(C[:s])!=1;neg-=w
   tab=Counter()
   v=[0]*(1<<N)
   for k in range(1,1<<N):
    low=k&-k;v[k]=v[k^low]+C[low.bit_length()-1]
    if v[k]==1:tab[((k&qmask).bit_count(),(k&~qmask).bit_count())]+=1
   for (i,j),h in tab.items():delta[i,j]+=w*Q(h,comb(s,i)*comb(b,j))
  assert all(v==int((i,j)in ((s,0),(0,b)))for (i,j),v in delta.items())
  prize=Q(factorial(s-1)*factorial(b-1),factorial(n));assert pos==1 and neg==1-prize and pos+neg==Q(data['opt'])
  print('PASS full physical incidence, separated marginal, sharp TV',n,s,pos,neg,pos+neg,flush=True)
