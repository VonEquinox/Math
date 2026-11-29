"""Generate stabilizer orbit representatives of k omitted pentavalent relation blocks, independent of any symmetry of the unknown outer lift."""
from polar_partial_gamma import info
from positive_orbits import G
from itertools import combinations
from polar_dd_audit import dd
from collections import Counter
import sys
def reps(k):
 I=info()[3];W=set(combinations(sorted(I),k));out=[]
 while W:
  d=min(W);O={tuple(sorted(g[j]for j in d))for g in G};assert O<=W;W-=O;out.append((d,len(O)))
 return out
if __name__=='__main__':
 for d,m in reps(int(sys.argv[1])):
  if 'rays'in sys.argv:
   R,n=dd(d,'/tmp/ico_polar_dd');print(*d,'raw',m,'extreme rays',n,'faces',len(R),flush=True)
  else:print(*d,m,flush=True)
