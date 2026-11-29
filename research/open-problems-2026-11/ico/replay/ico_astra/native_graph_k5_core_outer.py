from pathlib import Path
from itertools import combinations
from collections import Counter
from fractions import Fraction
import json
from residual_screen import sign,mul,sub,add,div,matrix_rank
p=Path(__file__).resolve().parent;D=p/'nativeGraph';Z=json.load((D/'forced233699955_1.json').open());Y=[[tuple(v)for v in r]for r in Z['S']];ids=json.load((D/'K5res10rows.json').open())['r'];X=[Y[i]for i in ids];V=list(zip(*X));bs=[]
for i,t in enumerate(V):
 if matrix_rank([V[k]for k in bs]+[t])>len(bs):bs.append(i)
 if len(bs)==4:break
A=[[w[k]for k in bs]for w in X];O=(0,0);neg=lambda a:(-a[0],-a[1]);summ=lambda z:__import__('functools').reduce(add,z,O);norm=lambda z:tuple(div(a,summ(z))for a in z)
def det(a,b,c):return summ([mul(a[0],sub(mul(b[1],c[2]),mul(b[2],c[1]))),mul(a[1],sub(mul(b[2],c[0]),mul(b[0],c[2]))),mul(a[2],sub(mul(b[0],c[1]),mul(b[1],c[0])))])
S=set()
for B in combinations(A,3):
 u=[det(*[a[:j]+a[j+1:]for a in B])for j in range(4)];u=[neg(a)if j%2 else a for j,a in enumerate(u)];x=[summ(mul(a,b)for a,b in zip(r,u))for r in A];g={sign(a)for a in x};g.discard(0)
 if len(g)==1:S.add(norm(x))
F=sorted(S);M=list(zip(*F));ct=Counter(sum(z==O for z in f)for f in F);cc=Counter(sum(z==O for z in v)for v in V);fi=[i for i,v in enumerate(V)if norm(v)in S];print('actual cone of 10 fixed rows rank4; all extreme rays count',len(S),'incidence degree',ct,'source native columns',cc,'observed extreme columns',len(fi),'each facet extreme incidences',[sum(v==O for v in r)for r in M],flush=True)
(D/'K5coreOuter.json').write_text(json.dumps({'rows':ids,'basis':bs,'facets':[sum(1<<j for j,a in enumerate(r)if a==O)for r in M],'actualAt':fi},separators=(',',':')))
