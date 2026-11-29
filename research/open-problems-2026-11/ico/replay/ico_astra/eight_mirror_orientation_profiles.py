"""All ordered tuples of 1--3 oriented physical reflection normals up to the honestly verified target symmetry, with ternary hemispheres, exact oriented angle signs, and literal native mirror permutations. No symmetry is imposed on an unknown outer."""
from eight_physical_mirror_pencils import h
from refined_cnf import O,sign,sub
from construct_ico import build,dot
from itertools import product
def go():
 V,F=build();L=list(map(int,(h/'eight_physical_mirrors.dat').read_text().split()));assert L.pop(0)==15;G0=[];H=[];D=[];index={};N=30
 for a in range(15):
  u,v=L[:2];m=tuple(L[2:32]);del L[:32];G0.append(m);i=next(k for k in range(N)if u>>k&1 and m[k]!=k);d=tuple(sub(z,w)for z,w in zip(V[i],V[m[i]]));assert sign(dot(V[i],d))>0
  for f,z in [(u,d),(v,tuple((-p,-q)for p,q in d))]:index[f]=len(H);H.append(f);D.append(z)
 G={tuple(range(N))};q=list(G)
 while q:
  m=q.pop()
  for pm in G0:
   t=tuple(pm[i]for i in m)
   if t not in G:G.add(t);q.append(t)
 def act(p,f):return sum(1<<p[j]for j in range(N)if f>>j&1)
 stab=[tuple(index[act(p,x)]for x in H)for p in G if act(p,H[0])==H[0]];assert len(stab)==4
 with(h/'eight_mirror_orientations.dat').open('w')as out:
  for n in range(1,4):
   already=set();rows=[]
   for r in product(range(30),repeat=n-1):
    t=(0,)+r
    if t in already:continue
    o={tuple(p[k]for k in t)for p in stab};already|=o;C=[0]*3**n
    for j in range(30):
     s=0
     for i,k in enumerate(t):s+=3**i*(1 if H[k]>>j&1 else 2 if H[k^1]>>j&1 else 0)
     C[s]+=1
    Q=[sign(dot(D[i],D[j]))for i in t for j in t];rows.append([len(o),*t,*Q,*C])
   assert len(already)==30**(n-1);print(n,len(rows),file=out)
   for r in rows:print(*r,file=out)
   print('true oriented mirror-',n,'tuples fixing only actual H3 orbit of first direction and stabilizer of4:',len(rows),'orbits; literal',len(already),flush=True)
if __name__=='__main__':go()
