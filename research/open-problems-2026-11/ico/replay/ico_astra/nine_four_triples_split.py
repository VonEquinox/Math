"""Nine nonzero projective transverse directions, exactly four collinear triples, two doubled pure directions, all ten short circuits actually failed. In the split 2+1 light-line case, contract the true stress along the direction used in two light lines: exactly the two native vertices on the remaining light line survive, and are antipodal by the independently proved K-row proportionality. The four heavy entries are a polar-conjugate double swap square on the native sphere. Enumerate all physical ten-target sets, no lift symmetry assumed."""
from eight_physical_mirror_pencils import h,build,neg
from fractions import Fraction as Q
from itertools import combinations
import json
def main():
 V,F=build();anti=[V.index(tuple(map(neg,p)))for p in V];it=iter((h/'eight_all_external_poles.dat').read_text().splitlines());n,L=map(int,next(it).split());X=[list(map(int,next(it).split()))for _ in range(n)];R=[list(map(int,l.split()[2:]))for l in(h/'eight_physical_mirrors.dat').read_text().splitlines()[1:]];G={tuple(range(30))};todo=list(G)
 while todo:
  u=todo.pop()
  for p in R:
   t=tuple(p[j]for j in u)
   if t not in G:G.add(t);todo.append(t)
 z=set();raw=0
 for l in it:
  a,b,pol,square,orb=map(int,l.split());A,B=X[a],X[b]
  if A[1]<4 or B[1]<3 or not square:continue
  ma,mb=A[5:],B[5:];A1=[(v,j)for v,j in enumerate(ma)if 0<=v<j];B1=[(v,j)for v,j in enumerate(mb)if 0<=v<j and j==anti[v]];S=set()
  for p in range(30):
   r,t=ma[p],mb[p]
   if r<0 or t<0:continue
   u=mb[r]
   if u>=0 and ma[t]==u and len({p,r,t,u})==4:S.add(tuple(sorted((p,r,t,u))))
  for x in S:
   for c,d in combinations(A1,2):
    for e in B1:
     w=tuple(sorted((*x,*c,*d,*e)))
     if len(set(w))==10:z.add(w);raw+=1
 print('nine-dir four triple 2+1 antipodal physical orbit-representative pairs evaluated; raw motif masks before same-set dedup',raw,'distinct before global G',len(z),flush=True);file0={(tuple(map(int,v[2:]))):i for i,l in enumerate((h/'gale_stress10_orbit_list.dat').open())if(v:=l.split())};orbs=set();seen=set();col=0
 for w in z:
  if w in seen:continue
  o={tuple(sorted(g[j]for j in w))for g in G};seen|=o;k=file0.keys()&o
  if k:assert len(k)==1;orbs|=k
  else:col+=1
 print('all actual physical labelled ten-sets',len(seen),'cyclic physical support orbits',len(orbs),'noncyclic orbits',col,flush=True)
 ok=[];need=[]
 for d in sorted(orbs):
  k='_'.join(map(str,d));p=h/'gamma10_dd_certificates'/(k+'.json')
  if p.exists()and Q(json.loads(p.read_text())['q'])>11:ok.append(d)
  else:need.append(d)
 (h/'nine_four_triple_tens.dat').write_text(''.join(' '.join(map(str,d))+'\n'for d in sorted(orbs)));print('existing strict physical certificates',len(ok),'remainder',len(need),flush=True)
if __name__=='__main__':main()
