"""Portable exact sharp contact capacity for two rows and q columns, here P° (rhombic triacontahedron). Arbitrary bounded E-section, all grid positions must be in P°. Includes ideal pencils and endpoints of all real parameter cells."""
from itertools import combinations
from collections import Counter,defaultdict
from functools import reduce,cmp_to_key
from math import lcm
from pathlib import Path
import json
from original16_direct_geometry import a,s,m,sg,D,cross,dot,norm,Z,I
from original16_exact_finish import P,E,div,O
h=Path(__file__).resolve().parent
def run():
 X0=[tuple(div(z,f[3])for z in f[:3])for f in E];U=lcm(*(x.denominator for v in X0 for z in v for x in z))
 X=[tuple((int(U*z[0]),int(U*z[1]))for z in v)for v in X0];n=len(X);assert n==32 and all(k.denominator==1 for v in P for z in v for k in z)
 F=[tuple(tuple(int(c)for c in z)for z in v[:3])+((U,0),)for v in P]
 sep=lambda f,x:a(dot(f[:3],x[:3]),m(f[3],x[3]))
 S=[[sep(f,v+(I,))for v in X]for f in F];assert all(sg(t)>=0 for r in S for t in r)
 K=[[j for j,y in enumerate(S)if y[i]==Z]for i in range(n)];V=Counter(map(len,K));assert V=={3:20,5:12}
 def elig(l):return sum(min(l[j]for j in k)>=0 or max(l[j]for j in k)<=0 for k in K)
 # All multiple chords: their four distinct vertices are necessarily coplanar.
 T=defaultdict(set);cy=0
 for i,j,k,l in combinations(range(n),4):
  if dot(cross(D(X[j],X[i]),D(X[k],X[i])),D(X[l],X[i]))!=Z:continue
  cy+=1
  for b,c,d in[(j,k,l),(k,j,l),(l,j,k)]:
   u=D(X[b],X[i]);v=D(X[d],X[c]);w=cross(u,v)
   if w==(Z,Z,Z):pole=norm(u+(Z,))
   else:
    z=next(ii for ii in range(3)if w[ii]!=Z);H=w[z];num=cross(D(X[c],X[i]),v)[z];assert num!=Z and num!=H
    if sg(m(num,s(num,H)))<0:continue
    pole=norm(tuple(a(m(H,k),m(num,q))for k,q in zip(X[i],u))+(H,))
   T[pole].update([tuple(sorted((i,b))),tuple(sorted((c,d)))])
 hist=Counter();W={0:(n,None),1:(0,None)}
 for d,G in T.items():
  k=len(G);assert len({j for y in G for j in y})==2*k
  b=[sg(sep(f,d))for f in F];v=elig(b);assert v>=2*k;hist[k,v]+=1
  if k not in W or v>W[k][0]:W[k]=(v,[d,sorted(G)])
 cmp=lambda x,y:sg(s(m(x[0],y[1]),m(x[1],y[0])))
 h1=Counter()
 for x,y in combinations(range(n),2):
  t=sorted([(r[x],r[y])for r in S if r[x]!=Z and r[y]!=Z],key=cmp_to_key(cmp));t=[z for i,z in enumerate(t)if not i or cmp(z,t[i-1])];r=[(Z,I),*t,(I,Z)]
  for A,B in t+[(a(v[0],w[0]),a(v[1],w[1]))for v,w in zip(r,r[1:])]:
   b=[sg(s(m(B,row[x]),m(A,row[y])))for row in S];v=elig(b);h1[v]+=1
   if v>W[1][0]:W[1]=(v,[x,y,A,B])
 C=[max(min(2*q,q+j,r[0])for j,r in W.items())for q in range(1,n+1)]
 print('PASS exact actual polar coordinate normalization',U,'coplanar physical four-sets',cy,'external poles',len(T),'all multiple chord spectra',sorted(hist.items()),'single line crossing strata',sorted(h1.items()),'maximum eligible by h',sorted((k,y[0])for k,y in W.items()),'sharp Cpolar(2,q)',C,flush=True)
 (h/'polar_two_source_shore_profile.json').write_text(json.dumps(dict(C=C,witnesses=W,hist={f'{x}:{y}':z for (x,y),z in hist.items()}),separators=(',',':'))+'\n')
if __name__=='__main__':run()
