"""Independent exact rows for dominant family at p=8..14; actual single Walsh direction is impossible mod 8."""
from orbit_excess import *
for i in(3,4,9):
 for a in per[i]:
  fr={w:spectrum(a,w)for w in W4};fs=[spectrum(a,127^(1<<k))for k in range(7)];
  if i==3:assert all(y%8==0 for y in fr.values())and not any(fs)
  if i in(4,9):
   w=-20 if i==4 else -10;assert sorted(fs)==[w]+[0]*6;j=fs.index(w);assert a[j]==0 and all(v==0 for k,v in fr.items()if k>>j&1)
ctx=[[sum(v.bit_count()==k and hit(A[i],v)for v in V)for k in(1,2,3)]for i in range(12)]
for p in range(8,15):
 atom=[3]*(p-8)+[4]*3+[9];h=25-p-len(atom);rs=[sum(ctx[i][k]for i in atom)+p*ctx[11][k]+h*ctx[5][k]-t for k,t in enumerate((70,210,350))];assert rs==[0,3,9];assert h>=0
z={3:1,5:1,6:1,112:6,8+16+32:1,8+16+64:1,8+32+64:1};assert sum(z.values())==12;assert sum(c*ch(v,15)for v,c in z.items())==6
print('PASS all actual effective markers and all 35 fourth spectra for each of the 105 +105 +840 true labelled high atoms; p=8..14 common surplus (0,3,9), F_{A+B}(e)=6 vs 10 mod8.')
