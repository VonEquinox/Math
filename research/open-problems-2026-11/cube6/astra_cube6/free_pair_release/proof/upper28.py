from collections import Counter
rows=[(1,1,0,0,0,0,0)]*3
for A,b in [((1,1),(1,1,-1,-1,0)),((1,-1),(1,0,1,0,0)),((0,0),(1,1,1,-1,0)),((0,0),(1,0,1,0,0)),((-1,1),(1,1,0,0,0))]:
 rows.extend(A+b[j:]+b[:j] for j in range(5))
assert len(rows)==28 and all(len(c)==7 and sum(c)==2 for c in rows)
y=[sum(sum(c[j]for j in range(6)if s>>j&1)==1 for c in rows)for s in range(64)]
assert y[0]==y[3]==0 and min(y[s]for s in range(64)if s not in (0,3))==11 and Counter(y)=={0:2,11:30,12:30,13:2}
print('PASS 28 native planes (five cycles and three copies), all 64 points checked, actual pair-hole multiplicity zero.')

full=[]
for seed in ("0000212","0011111","0101012","0110111"):
 b=tuple(map(int,seed))
 for k in range(7):
  s=b[k:]+b[:k];full.append(tuple(1-z for z in s))
assert len(full)==28
y=[sum(sum(c[j]for j in range(6)if v>>j&1)==1 for c in full)for v in range(64)]
assert y[0]==0 and Counter(y[1:])=={11:28,12:14,13:14,14:7}
print("PASS four cyclic seeds of length seven cover all 63 unpunctured points: f(6,11)=28 follows from the punctured lower bound.")
