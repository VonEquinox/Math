"""Exact projective intersection of every pair of vertex chords, classifying finite points in the target separately from points outside or at infinity."""
from refined_cnf import *
from reflection_search import vs,fs,F
from construct_ico import U,add,neg
from residual_screen import div
def run(n):
 V=vs if n==30 else [tuple(div(x,F[f][1])for x in F[f][0])for f in fs]
 D=list(combinations(range(n),2));d={q:i for i,q in enumerate(D)};raw=Path('/tmp/ico_grid'+('polar'if n==32 else'')+'.dat').read_text().splitlines();cop={tuple(map(int,q.split()))for q in raw[1:]}
 points={};inter=[];counts={};outside={}
 def pid(P):
  v=next(x for x in P if x!=O);Q=tuple(div(x,v)for x in P);return points.setdefault(Q,len(points)+1)
 for i,(a,b)in enumerate(D):
  for j,(c,d0)in enumerate(D[:i]):
   v=set((a,b))&set((c,d0))
   if v:loc='endpoint';k=pid(V[v.pop()]+(U,))
   elif tuple(sorted((a,b,c,d0)))in cop:
    E=[sub(y,x)for x,y in zip(V[a],V[b])];G=[sub(y,x)for x,y in zip(V[c],V[d0])];T=[sub(y,x)for x,y in zip(V[a],V[c])];ij=next(((p,q,sub(mul(E[p],G[q]),mul(E[q],G[p])))for p,q in combinations(range(3),2)if mul(E[p],G[q])!=mul(E[q],G[p])),None)
    if ij is None:loc='infinity';k=pid(tuple(E)+(O,))
    else:
     p,q,det=ij;t=div(sub(mul(T[p],G[q]),mul(T[q],G[p])),det);s=div(sub(mul(T[p],E[q]),mul(T[q],E[p])),det)
     X=tuple(add(x,mul(t,y))for x,y in zip(V[a],E));Y=tuple(add(x,mul(s,y))for x,y in zip(V[c],G));assert X==Y
     inside=sign(t)>=0 and sign(sub(U,t))>=0;assert inside==(sign(s)>=0 and sign(sub(U,s))>=0);loc='interior'if inside else'outside';k=pid(X+(U,))
   else:continue
   counts[loc]=counts.get(loc,0)+1;sign0=1 if loc in('endpoint','interior')else-1;assert outside.setdefault(k,sign0)==sign0;inter.append((i,j,sign0*k))
 with open(f'/tmp/ico_chords{n}.dat','w')as g:
  print(n,len(D),len(inter),file=g)
  for q in inter:print(*q,file=g)
 print(n,'proper projective intersection pairs by location',counts,'distinct meeting points',len(points),'finiteinside distinct',sum(x==1 for x in outside.values()),flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
