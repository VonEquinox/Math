from real_rays import *
from native_global_balance_joint_exact import Gp
from original_eleven_cone_game import A
from collections import Counter
from itertools import combinations
import subprocess,tempfile,json
Q0=json.loads((P/'t10_s3_three_direction_refined.json').read_text())
X=set()
for phase in ('inside','outside'):
 for ix,T,P2,P3,P4,_ in json.loads((P/f't10_s3_three_gale_{phase}_circuits.json').read_text()):
  if len(P2)+len(P3)+len(P4)!=19:continue
  a,b,m,U=Q0[ix]
  mask=[1<<i for i,c in enumerate(a)for _ in range(sum(c))]+[7^(1<<i)for i,c in enumerate(b)for _ in range(c)]
  mask+=[7]*(10-len(mask))
  scopes=[]
  for q in (*P2,*P3):
   zz=0
   for i,r in enumerate(mask):
    if q>>i&1:zz|=r
   scopes.append(7^zz)
  X.add(tuple(scopes.count(m)for m in range(1,8)))
def perm(m,g):return sum(1<<g[i]for i in range(len(g))if m>>i&1)
S=tuple(map(tuple,data0()[0]));T={r:i for i,r in enumerate(S)}
W=[]
for cp,pp in Gp:
 rp=[]
 for a in S:
  row=[O]*30
  for j,r in enumerate(a):row[cp[j]]=r
  rp.append(T[tuple(row)])
 W.append((tuple(cp),tuple(rp)))
Y=[(E,Z)for E,Z,meta in json.loads((P/'rank5_all_real_graph_zeros.json').read_text())if meta[0][-1]==20]
assert len(Y)==12
def point(E,Z):
 return [(sum(1<<j for j,a in enumerate(E)if p in a),z)for p,z in enumerate(Z)]
for E,Z in Y:
 R0=point(E,Z)
 J0=[i for i,(m,n) in enumerate(R0)if m.bit_count()>=2]
 local=[(1<<J0.index(a))|(1<<J0.index(b)) for a,b in E if a in J0 and b in J0]
 Jbest=[J for J in range(1<<len(J0)) if sum(J&f==f for f in local)-J.bit_count()>=10]
 assert len(J0)==14 and Jbest==[(1<<14)-1]
def pts(a,b,X):
 p=point(a,b)
 return tuple(sorted((perm(m,c),perm(n,r))for m,n in p for c,r in [X]))
I={(tuple(sorted(point(E,Z)))):i for i,(E,Z)in enumerate(Y)}
J=set(I);G=[]
while J:
 q=min(J);k=I[q];E,Z=Y[k]
 O0={pts(E,Z,g) for g in W};assert O0<=J;J-=O0
 orbit=[g for g in W if pts(E,Z,g)==q]
 R=point(E,Z);Rmap={p:i for i,p in enumerate(R)}
 S={i for i,(m,z)in enumerate(R)if m.bit_count()>=2}
 r0=[]
 while S:
  i=min(S);m,n=R[i]
  O1={Rmap[perm(m,c),perm(n,r)]for c,r in orbit};assert O1<=S;S-=O1
  r0.append(i)
 print('actual W20 H3 orbit',len(O0),'b reps',r0,'size',len(orbit),flush=True)
 G.append((E,Z,r0))
F0=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text());F=[r for u in F0.values()for r in u]
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
I=[*(x for q in K for x in q),len(F),*F,len(X),*(x for s in sorted(X)for x in s),len(G)]
for E,Z,r0 in G:I.extend((len(r0),*r0,*(x for e in E for x in e)))
if __name__=='__main__':
 with tempfile.TemporaryDirectory(prefix='ico_w20_21_')as d:
  f=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_s3_three_w20_saturated.cpp','-o',f],check=True)
  with (P/'t10_s3_three_w20_saturated_candidates.dat').open('w')as out:
   subprocess.run([f],input=' '.join(map(str,I))+'\n',text=True,stdout=out,check=True)
