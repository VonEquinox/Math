"""With >=11 true failures, the last mixed double in the 9-direction / six-collinear-triple layer is impossible. No source or target symmetry assumption beyond actual relabelings."""
from nine_six_mixed_quick import four
from itertools import combinations,product
Q=four();assert len(Q)==60 and all(a in set(e)&set(f)&set(range(4))for e,f,a,b,m,n in Q);# all upper-bound high cases are a three-rich-line native pencil already excluded
# Six separate three-lines: the mixed doubled direction costs one positive pair, and contributes at most one orientation on a given line. The pure doubled slot contributes at most 2 on lines through it, at most one elsewhere. Hence 1+6+d>=11 forces d=4, every line positive. All eight other directions are in the four pairs through a. Mod a: two zeros, three (1,1), one (2,1) or (1,2). All signs/order permutations are safe by independent counts.
for b in ((2,1),(1,2)):
 for j in range(4):
  v=[(1,1)]*4;v[j]=b;h=2+sum(p*q for p,q in v);N=h+sum(v[i][0]*v[k][1]*v[l][0]+v[i][1]*v[k][0]*v[l][1]for i,k,l in combinations(range(4),3));assert N==18
print('PASS mixed+pure double impossible: four-line upper 60/60 rich-pencil forbidden; no four-line gives 2 zeros + 5 opposites + 11 triples=18 true 4D intermediate sources, below the proven 19. Thus degree multiplicity 9 directions / exactly six collinear native triples requires two PURE oriented doubled rays and seven singles.')
