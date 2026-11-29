"""Produce compact source table for every K5 calibration region D. Index table by actual subsets of the ten fixed faces, not canonical variable names. A true profile with D containing all and only possible uncalibrated blocks is enlarged to a compatible rectangle using Γ for the surviving equations; it is explicitly forbidden to serve D and the two compulsory hinge rows. The table is conservatively valid for full-box and direction-group quota cuts. We save only exact rays/rectangles for genuine group orbit representatives; C++ expands physical permutations lazily or once. Optional 'cold' uses independently computed rank-DD on reversed rowspace basis, with output compared entry-by-entry."""
from native_graph_k5_cal1_quota import *
z=t/'cal2';at=z/'shapeAtlas';at.mkdir(exist_ok=True);gperm=[];gfix=[];gg=S0['m'];js=S0['columns'];base={i for i in range(30)if gg>>i&1};nb=list(map(norm,S))
for line in(p/'eleven_native/H3target.dat').open():
 q=list(map(int,line.split()));
 if {q[i]for i in base}!=base:continue
 r=[js.index(q[i])for i in js];rc=[nb.index(norm([u[j]for j in r]))for u in S];jc=[r.index(i)for i in range(30)];fc=[fixed.index(rc[j])for j in fixed];gperm.append((rc,jc,fc));gfix.append(fc)
assert len(gperm)==20 and len({tuple(a)for a in gfix})==20;allr=sum(1<<i for i in range(24)if i not in H)
def imagef(ms,g):return sum(1<<b for j,b in enumerate(g)if ms>>j&1)
if __name__=='__main__':
 sh,mo=map(int,sys.argv[1:]);Q0=sorted(orbits.keys()|{0});
 for j,m in enumerate(Q0):
  if j%mo!=sh:continue
  dest=at/f'{m}.txt';r=raycone(m);allowed=allr^sum(1<<u for j,u in enumerate(fixed)if m>>j&1);R=rectangles(r,allowed)
  with dest.open('w')as fo:
   print(len(r),len(R),file=fo);print(*sorted(r),file=fo)
   for a,b in R:print(a,b,file=fo)
  print('Gamma source atlas',m,len(r),len(R),flush=True)
 # deterministic shared group file safer atomic rename per worker
 if sh==0:
  with(at/'group.dat').open('w')as f:
   print(24,30,*H,*fixed,file=f)
   for a,b,g in gperm:print(*a,*b,*g,file=f)
