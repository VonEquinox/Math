"""Double independent planar cap: projective order alternation vs sign of literal two-dimensional integer determinants. All sign reversals, parallel multiplicities and line orders are admitted."""
from itertools import product,permutations,combinations
def compute(z,groups):
 m=0;d=0
 for p in set(permutations(groups)):
  for s in product(*[set((g,g[::-1]))for g in p]):
   t=z+sum(a*b for a,b in s);t+=sum(s[i][0]*s[j][1]*s[k][0]+s[i][1]*s[j][0]*s[k][1]for i,j,k in combinations(range(len(s)),3));m=max(m,t)
   src=[(eps,eps*j)for j,(a,b)in enumerate(s)for x,eps in((a,1),(b,-1))for _ in range(x)];det=lambda a,b:a[0]*b[1]-a[1]*b[0];c=z+sum(not det(a,b)and a[0]*b[0]<0 for a,b in combinations(src,2));c+=sum(min(det(a,b),det(b,c),det(c,a))>0 or max(det(a,b),det(b,c),det(c,a))<0 for a,b,c in combinations(src,3));assert t==c;d=max(c,d)
 assert m==d;return m
if __name__=='__main__':
 for g,m in [([(1,1)]*3+[(1,0)]*2,17),([(1,1)]*4,15),([(1,1)]*3+[(2,0)],14),([(2,1),(1,1),(1,1),(1,0)],15),([(3,0),(1,1),(1,1),(1,0)],15)]:
  assert compute(3,g)==m;print('PASS literal rank2 positive circuits incl zero and pairs',g,m,flush=True)
